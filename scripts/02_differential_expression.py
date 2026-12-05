#!/usr/bin/env python3
"""Differential expression of each silenced target against the Cneg controls.

Usage: pixi run de
       pixi run de --n-cpus 2

Writes results/GSE292101_DE_results.csv and docs/data.json (read by the webpage).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

TARGETS = ["ND1", "ND2", "ND3", "ND4L", "ND5", "CYTB", "COX1", "COX2", "COX3", "ATP6", "ATP8"]
ROOT = Path(__file__).resolve().parent.parent


def clean(values):
    """Represent missing values as JSON null for the browser."""
    return [None if not np.isfinite(x) else float(f"{x:.3g}") for x in values]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path, help="Raw GEO gene count table (TSV)")
    parser.add_argument("--n-cpus", type=int, default=4,
                        help="Number of worker CPUs (default: 4; use 1 for less memory)")
    args = parser.parse_args()
    if not args.counts.is_file():
        parser.error(f"Count table not found: {args.counts}")
    if args.n_cpus < 1:
        parser.error("--n-cpus must be at least 1")

    print(f"Reading {args.counts}", flush=True)
    d = pd.read_csv(args.counts, sep="\t")
    required = {"gene_id", "gene_name"}
    missing = required - set(d.columns)
    if missing:
        parser.error(f"Count table is missing columns: {', '.join(sorted(missing))}")
    samples = [c for c in d.columns[1:] if c.rsplit("_", 1)[-1].isdigit()]
    conditions = {s.rsplit("_", 1)[0] for s in samples}
    missing = {"Cneg", *TARGETS} - conditions
    if missing:
        parser.error(f"Count table is missing samples for: {', '.join(sorted(missing))}")

    # drop weakly expressed genes
    d = d[d[samples].mean(axis=1) >= 10].reset_index(drop=True)

    # use gene symbols, adding the Ensembl ID where a symbol is missing or repeated
    name = d["gene_name"].fillna(d["gene_id"])
    name = name.where(~name.duplicated(keep=False), name + "|" + d["gene_id"])
    counts = d[samples].T
    counts.columns = name

    meta = pd.DataFrame({
        "condition": [s.split("_")[0] for s in samples],
        "rep": ["r" + s.split("_")[1] for s in samples],
    }, index=samples)

    # replicate is in the model because replicates 1-2 differ from 3-4
    print(f"Fitting {len(counts.columns)} genes across {len(samples)} samples "
          f"using {args.n_cpus} CPUs. This may take a while.", flush=True)
    dds = DeseqDataSet(counts=counts, metadata=meta, design="~rep+condition",
                      n_cpus=args.n_cpus, quiet=True)
    dds.deseq2()

    results = {}
    for target in TARGETS:
        stats = DeseqStats(dds, contrast=["condition", target, "Cneg"],
                           n_cpus=args.n_cpus, quiet=True)
        stats.summary()
        results[target] = stats.results_df
        changed = (stats.results_df["padj"] < 0.05).sum()
        print(f"{target}: {changed} genes with adjusted p < 0.05", flush=True)

    # long table of all results
    (ROOT / "results").mkdir(exist_ok=True)
    long = pd.concat([results[t].assign(ko=t, gene=results[t].index) for t in TARGETS])
    long = long.rename(columns={"log2FoldChange": "log2fc"})
    long[["ko", "gene", "log2fc", "padj", "pvalue", "baseMean"]].to_csv(
        ROOT / "results" / "GSE292101_DE_results.csv", index=False, float_format="%.4g")


    # compact file for the webpage
    genes = list(results[TARGETS[0]].index)
    (ROOT / "docs").mkdir(exist_ok=True)
    (ROOT / "docs" / "data.json").write_text(json.dumps({
        "genes": genes,
        "kos": TARGETS,
        "fc": [clean(results[t]["log2FoldChange"]) for t in TARGETS],
        "pv": [clean(results[t]["padj"]) for t in TARGETS],
    }, separators=(",", ":"), allow_nan=False), encoding="utf-8")
    print(f"{len(genes)} genes tested")
    print(f"Full results: {ROOT / 'results' / 'GSE292101_DE_results.csv'}")
    print(f"Webpage data: {ROOT / 'docs' / 'data.json'}")
    print("Preview with: pixi run serve (open http://localhost:8000)")
    print("Publish docs/index.html and docs/data.json through GitHub Pages "
          "using the main branch and /docs folder.")


if __name__ == "__main__":
    main()
