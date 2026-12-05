#!/usr/bin/env python3
"""COX1 silencing time course: differential protein abundance from MaxQuant output.
 
Usage: pixi run proteomics
       python scripts/03_proteomics.py data/MaxQ_txt_COX1-KD/proteinGroups.txt
 
At each time point, COX1-KD is compared with Cneg using log2 LFQ intensities,
the model log2(LFQ) ~ replicate + condition, and a moderated t-test (empirical
Bayes variance shrinkage, as in limma). Missing values are not imputed.
 
Writes results/PXD061876_DE_proteins.csv and docs/proteomics.json.
If results/GSE292101_DE_results.csv exists, COX1 RNA changes are added.
"""
import argparse
import json
import re
from pathlib import Path
 
import numpy as np
import pandas as pd
from scipy import special, stats
 
ROOT = Path(__file__).resolve().parent.parent
TIMES = ["08h", "16h", "1day", "2days", "3days"]
LABELS = ["8 h", "16 h", "24 h", "48 h", "72 h"]
MIN_VALID = 3  # values needed in each condition
 
 
def trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        step = tri * (1 - tri / x) / special.polygamma(2, y)
        y += step
        if abs(step / y) < 1e-8:
            break
    return y
 
 
def moderate(s2, df):
    """Estimate the prior variance and prior degrees of freedom (Smyth 2004)."""
    if len(s2) < 2:
        raise ValueError("At least two tested protein groups are needed for variance moderation.")
    s2 = np.maximum(s2, 1e-8)
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
    excess = np.var(e, ddof=1) - np.mean(special.polygamma(1, df / 2))
    if excess <= 0:
        return np.exp(e.mean()), 1e6
    d0 = 2 * trigamma_inverse(excess)
    s0 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
    return s0, d0
 
 
def bh(p):
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty_like(p)
    out[order] = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1)
    return out
 
 
def compare(values, info):
    """values: proteins x samples (log2); info: condition and rep per sample."""
    rows = []
    is_kd = (info["condition"] == "COX1-KD").to_numpy()
    for protein, y in zip(values.index, values.to_numpy()):
        ok = np.isfinite(y)
        if (ok & is_kd).sum() < MIN_VALID or (ok & ~is_kd).sum() < MIN_VALID:
            continue
        # Rebuild replicate contrasts on observed samples so loss of the reference
        # replicate does not create an artificial rank deficiency.
        observed_reps = info["rep"].to_numpy()[ok]
        reps = sorted(set(observed_reps))
        x = np.column_stack([np.ones(ok.sum()), is_kd[ok].astype(float)]
                            + [(observed_reps == r).astype(float) for r in reps[1:]])
        rank = np.linalg.matrix_rank(x)
        df = ok.sum() - rank
        if df < 1 or rank != x.shape[1]:
            continue
        inv = np.linalg.pinv(x.T @ x)
        beta = inv @ x.T @ y[ok]
        s2 = ((y[ok] - x @ beta) ** 2).sum() / df
        rows.append((protein, beta[1], s2, df, inv[1, 1]))
    r = pd.DataFrame(rows, columns=["id", "log2fc", "s2", "df", "v"]).set_index("id")
    s0, d0 = moderate(r["s2"].to_numpy(), r["df"].to_numpy().astype(float))
    post = (d0 * s0 + r["df"] * r["s2"]) / (d0 + r["df"])
    t = r["log2fc"] / np.sqrt(post * r["v"])
    r["pvalue"] = 2 * stats.t.sf(np.abs(t), r["df"] + d0)
    r["padj"] = bh(r["pvalue"].to_numpy())
    return r[["log2fc", "pvalue", "padj"]]
 
 
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protein_groups", type=Path, help="MaxQuant proteinGroups.txt")
    args = parser.parse_args()
    if not args.protein_groups.is_file():
        parser.error(f"Protein table not found: {args.protein_groups}")
    d = pd.read_csv(args.protein_groups, sep="\t", low_memory=False)
    raw_count = len(d)
    required = {"Majority protein IDs", "Gene names"}
    if missing := required - set(d.columns):
        parser.error(f"Missing columns: {', '.join(sorted(missing))}")
 
    # remove contaminants, decoy hits and site-only identifications
    for col in ["Reverse", "Potential contaminant", "Only identified by site"]:
        if col in d:
            d = d[d[col].fillna("") != "+"]
 
    pattern = re.compile(r"^LFQ intensity (Rep\d+) (Cneg|COX1-KD) (\w+)$")
    found = {c: m.groups() for c in d.columns if (m := pattern.match(c))}
    if not found:
        examples = [c for c in d.columns if "intensity" in c.lower()][:10]
        raise SystemExit(f"No 'LFQ intensity ...' sample columns found. Intensity columns: {examples}")
    info = pd.DataFrame(found.values(), index=list(found), columns=["rep", "condition", "time"])
    print(f"{len(info)} samples, {len(d)} protein groups after filtering")
 
    for time in TIMES:
        subset = info[info["time"] == time]
        if subset.empty or subset.duplicated(["rep", "condition"]).any():
            parser.error(f"Missing or duplicate sample columns for {time}")
        counts = subset.groupby("condition").size()
        if any(counts.get(c, 0) < MIN_VALID for c in ["Cneg", "COX1-KD"]):
            parser.error(f"At least {MIN_VALID} samples per condition required for {time}")
    d = d.set_index("Majority protein IDs")
    if d.index.has_duplicates or d.index.isna().any():
        parser.error("Protein group IDs must be present and unique")
    gene = d["Gene names"].fillna("").astype(str).str.split(";").str[0]
    gene = gene.where(gene != "", d.index.to_series().str.split(";").str[0])
    gene = gene.where(~gene.duplicated(keep=False), gene + "|" + d.index.to_series().str.split(";").str[0])
 
    log = np.log2(d[info.index].apply(pd.to_numeric, errors="coerce").where(lambda v: v > 0))
    print("\nquantified proteins and median log2 LFQ per sample:")
    print(pd.DataFrame({"proteins": log.count(), "median": log.median().round(2)}).to_string())
 
    qc = pd.DataFrame({"proteins_quantified": log.count(), "median_log2_lfq": log.median()})
    qc = info.join(qc).rename_axis("sample").reset_index()
    results = {}
    for time, label in zip(TIMES, LABELS):
        cols = info.index[info["time"] == time]
        if len(cols) == 0:
            print(f"no samples for {time}")
            continue
        results[label] = compare(log[cols], info.loc[cols])
        r = results[label]
        sig = r["padj"] < 0.05
        print(f"{label}: {len(r)} tested, {(sig & (r.log2fc > 0)).sum()} up, "
              f"{(sig & (r.log2fc < 0)).sum()} down (adjusted p < 0.05)")
 
    long = pd.concat([r.assign(time=t, gene=gene.loc[r.index]) for t, r in results.items()])
    (ROOT / "results").mkdir(exist_ok=True)
    long.reset_index()[["time", "gene", "id", "log2fc", "pvalue", "padj"]].to_csv(
        ROOT / "results" / "PXD061876_DE_proteins.csv", index=False, float_format="%.10g")
 
    (ROOT / "docs").mkdir(exist_ok=True)
    qc.to_csv(ROOT / "results" / "PXD061876_sample_qc.csv", index=False)
    # Include the complete table beside the static page for GitHub Pages downloads.
    (ROOT / "docs" / "PXD061876_DE_proteins.csv").write_bytes(
        (ROOT / "results" / "PXD061876_DE_proteins.csv").read_bytes())
    ids = [i for i in d.index if any(i in r.index for r in results.values())]
 
    def clean(s):
        return [None if not np.isfinite(x) else float(f"{x:.6g}") for x in s]
 
    out = {"target": "COX1", "control": "Cneg", "accession": "PXD061876",
           "method": {"design": "log2(LFQ) ~ replicate + condition",
                      "test": "empirical Bayes moderated t-test (limma-style; Python implementation)",
                      "multiple_testing": "Benjamini-Hochberg within each time point",
                      "min_valid_per_condition": MIN_VALID, "imputation": False},
           "protein_groups_input": raw_count, "protein_groups_filtered": len(d),
           "samples": qc.to_dict(orient="records"), "ids": ids,
           "symbols": d.loc[ids, "Gene names"].fillna("").str.split(";").str[0].tolist(),
           "times": list(results), "genes": [gene[i] for i in ids],
           "fc": [clean(r["log2fc"].reindex(ids)) for r in results.values()],
           "pv": [clean(r["padj"].reindex(ids)) for r in results.values()],
           "raw_pv": [clean(r["pvalue"].reindex(ids)) for r in results.values()],
           "rna": None}
 
    rna_file = ROOT / "results" / "GSE292101_DE_results.csv"
    if rna_file.exists():
        rna = pd.read_csv(rna_file)
        rna = rna[rna["ko"] == "COX1"].copy()
        rna["symbol"] = rna["gene"].str.split("|").str[0]
        # Ambiguous RNA symbols cannot be matched uniquely to a protein group.
        rna = rna[~rna["symbol"].duplicated(keep=False)].set_index("symbol")["log2fc"]
        out["rna"] = clean(rna.reindex(out["symbols"]).astype(float))
        print(f"\nmatched {sum(v is not None for v in out['rna'])} proteins to COX1 RNA results")
    else:
        print("\nRNA results not found; run `pixi run de` first to add RNA vs protein")
 
    (ROOT / "docs").mkdir(exist_ok=True)
    (ROOT / "docs" / "proteomics.json").write_text(json.dumps(out, separators=(",", ":"), allow_nan=False))
    print("wrote results/PXD061876_DE_proteins.csv and docs/proteomics.json")
 
 
if __name__ == "__main__":
    main()
 