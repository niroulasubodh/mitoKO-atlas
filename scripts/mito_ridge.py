#!/usr/bin/env python3
"""Ridge baseline: predict the transcriptional response to a gene perturbation.

Predicts all measured genes by default; --targets mt restricts to the mtDNA genes.

Inputs
  --bulk       pseudobulk .h5ad (perturbations x genes), normalized to controls
  --mitocarta  Human.MitoCarta3.0.xls
  --extra      optional CSV of extra gene features (first column = gene symbol)

  python mito_ridge.py --bulk K562_gwps_normalized_bulk_01.h5ad --mitocarta Human.MitoCarta3.0.xls
  python mito_ridge.py --demo      # synthetic data, checks that the code runs
"""
import argparse

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, KFold

MT_GENES = ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
            "MT-CYB", "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ATP8"]
ALPHAS = [0.1, 1, 10, 100, 1000]


def load_bulk(path):
    import anndata as ad
    a = ad.read_h5ad(path)
    names = a.var["gene_name"] if "gene_name" in a.var else a.var_names
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    df = pd.DataFrame(X, index=a.obs_names, columns=np.asarray(names).astype(str))
    df = df.loc[:, ~df.columns.duplicated()]
    df = df[~df.index.str.contains("non-targeting")]
    # Replogle row names look like "<id>_<GENE>_<promoter>_<ENSG>"
    df.index = [n.split("_")[1] if n.count("_") >= 3 else n for n in df.index]
    # genes with several promoters are averaged
    return df.groupby(level=0).mean()


def load_mitocarta(path):
    mc = pd.read_excel(path, sheet_name="A Human MitoCarta3.0").set_index("Symbol")
    mc = mc[~mc.index.duplicated()]
    paths = mc["MitoCarta3.0_MitoPathways"].fillna("").astype(str)
    sets = paths.map(lambda s: list(dict.fromkeys(p.strip() for p in s.split("|") if p.strip() not in ("", "0"))))
    # include every level of the hierarchy ("A", "A > B", "A > B > C")
    expanded = sets.map(lambda ps: {" > ".join(p.split(" > ")[:i + 1])
                                    for p in ps for i in range(len(p.split(" > ")))})
    pathway = pd.get_dummies(expanded.map(list).explode()).groupby(level=0).max()
    loc = pd.get_dummies(mc["MitoCarta3.0_SubMitoLocalization"].fillna("unknown"), prefix="loc")
    feats = pathway.reindex(mc.index, fill_value=0).join(loc).astype(float)
    # group for the pathway holdout: the first listed pathway, down to level 2
    group = sets.map(lambda ps: " > ".join(ps[0].split(" > ")[:2]) if ps else "")
    group = pd.Series([g or f"none:{s}" for s, g in group.items()], index=group.index)
    return feats, group


def pearson_rows(a, b):
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return np.divide((a * b).sum(1), den, out=np.full(len(a), np.nan), where=den > 1e-12)


def splits(X, groups, by_group, k=5):
    if by_group:
        n = min(k, len(np.unique(groups)))
        return GroupKFold(n).split(X, groups=groups)
    return KFold(min(k, len(X)), shuffle=True, random_state=0).split(X)


def pick_alpha(X, Y, groups, by_group):
    """Inner cross-validation on training genes only."""
    folds = list(splits(X, groups, by_group, k=4))
    err = [sum(((Ridge(a).fit(X[i], Y[i]).predict(X[j]) - Y[j]) ** 2).sum() for i, j in folds)
           for a in ALPHAS]
    return ALPHAS[int(np.argmin(err))]


def evaluate(X, Y, groups, by_group):
    pred, base = np.zeros_like(Y), np.zeros_like(Y)
    alphas = []
    for tr, te in splits(X, groups, by_group):
        alpha = pick_alpha(X[tr], Y[tr], groups[tr], by_group)
        alphas.append(alpha)
        base[te] = Y[tr].mean(0)  # shared response
        pred[te] = Ridge(alpha).fit(X[tr], Y[tr]).predict(X[te])
    mse, mse_base = ((pred - Y) ** 2).mean(), ((base - Y) ** 2).mean()
    # correlation of the gene-specific part, after removing the shared response
    r = pearson_rows(pred - base, Y - base)
    summary = {"mse_mean_baseline": mse_base, "mse_ridge": mse,
               "skill_vs_mean": 1 - mse / mse_base,
               "median_residual_r": np.nanmedian(r), "alphas": alphas}
    return summary, pred, base


def demo_data(seed=0):
    rng = np.random.default_rng(seed)
    genes = [f"G{i}" for i in range(300)]
    group = pd.Series([f"path{i % 20}" for i in range(300)], index=genes)
    feats = pd.DataFrame(rng.binomial(1, 0.15, (300, 40)).astype(float), index=genes)
    Y = feats.values @ rng.normal(0, 0.3, (40, 13)) + 0.5 + rng.normal(0, 0.5, (300, 13))
    return pd.DataFrame(Y, index=genes, columns=MT_GENES), feats, group


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bulk")
    p.add_argument("--mitocarta")
    p.add_argument("--extra")
    p.add_argument("--out", default="ridge_predictions.csv")
    p.add_argument("--targets", choices=["all", "mt"], default="all")
    p.add_argument("--demo", action="store_true")
    args = p.parse_args()

    if args.demo:
        bulk, feats, group = demo_data()
    elif args.bulk and args.mitocarta:
        bulk = load_bulk(args.bulk)
        feats, group = load_mitocarta(args.mitocarta)
    else:
        p.error("give --bulk and --mitocarta, or --demo")

    if args.targets == "mt":
        targets = [g for g in MT_GENES if g in bulk.columns]
    else:
        # drop genes with missing or infinite values
        targets = list(bulk.columns[np.isfinite(bulk.values).all(0)])
    if not targets:
        raise SystemExit("No usable target genes found in the expression columns.")
    if args.extra:
        extra = pd.read_csv(args.extra, index_col=0)
        extra = (extra - extra.mean()) / extra.std().replace(0, 1)
        feats = feats.join(extra, how="inner")

    genes = bulk.index.intersection(feats.index)
    Y = bulk.loc[genes, targets].values.astype(float)
    keep = np.isfinite(Y).all(1)
    genes, Y = genes[keep], Y[keep]
    X = feats.loc[genes].fillna(0).values.astype(float)
    groups = group.loc[genes].values.astype(str)
    if len(genes) < 20:
        raise SystemExit(f"Only {len(genes)} perturbed genes matched; check gene names.")
    print(f"{len(genes)} perturbations, {X.shape[1]} features, {len(targets)} target genes")

    for label, by_group in [("random gene holdout", False), ("pathway holdout", True)]:
        s, pred, base = evaluate(X, Y, groups, by_group)
        print(f"\n== {label} ==")
        for k, v in s.items():
            print(f"{k:>20}: {v if k == 'alphas' else round(float(v), 4)}")
        per_gene = 1 - ((pred - Y) ** 2).mean(0) / ((base - Y) ** 2).mean(0)
        per_gene = pd.Series(per_gene, index=targets, name="skill")
        mt = per_gene[per_gene.index.isin(MT_GENES)]
        if len(mt):
            print("mtDNA genes:", mt.round(3).to_dict())
        print("best predicted genes:", per_gene.nlargest(10).round(3).to_dict())
        tag = "pathway" if by_group else "random"
        pd.DataFrame(pred, index=genes, columns=targets).to_csv(f"{tag}_{args.out}")


if __name__ == "__main__":
    main()
