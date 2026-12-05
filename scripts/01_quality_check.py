#!/usr/bin/env python3
"""Sample quality checks on the raw gene count table.

Usage: python scripts/01_quality_check.py data/GSE292101_Raw_gene_counts.txt
"""
import sys

import numpy as np
import pandas as pd

d = pd.read_csv(sys.argv[1], sep="\t")
# sample columns end in a replicate number, e.g. ND1_2
samples = [c for c in d.columns[1:] if c.rsplit("_", 1)[-1].isdigit()]
counts = d[samples]
print(f"{len(samples)} samples, {len(d)} genes")

# sequencing depth, genes detected and mitochondrial read fraction
mito = d["gene_chr"].astype(str) == "MT"
print(pd.DataFrame({
    "million_reads": (counts.sum() / 1e6).round(1),
    "genes_detected": (counts > 0).sum(),
    "percent_mito": (counts[mito].sum() / counts.sum() * 100).round(1),
}).to_string())

# log counts-per-million on the 2000 most variable expressed genes
kept = counts[(counts >= 10).sum(axis=1) >= 3]
logcpm = np.log2(kept / kept.sum() * 1e6 + 1)
logcpm = logcpm.loc[logcpm.var(axis=1).nlargest(2000).index]

# average correlation between samples sharing a replicate number or a target
r = logcpm.corr().to_numpy(copy=True)
np.fill_diagonal(r, np.nan)
target = np.array([s.split("_")[0] for s in samples])
rep = np.array([s.split("_")[1] for s in samples])
print("\nmean correlation, same replicate:", np.nanmean(r[rep[:, None] == rep]).round(4))
print("mean correlation, different replicate:", np.nanmean(r[rep[:, None] != rep]).round(4))
print("mean correlation, same target:", np.nanmean(r[target[:, None] == target]).round(4))

# principal components, to spot batch effects and outliers
x = logcpm.sub(logcpm.mean(axis=1), axis=0).to_numpy().T
u, w, _ = np.linalg.svd(x, full_matrices=False)
print("\nvariance explained by PC1-3:", (w ** 2 / (w ** 2).sum())[:3].round(3))
print(pd.DataFrame((u * w)[:, :3], index=samples, columns=["PC1", "PC2", "PC3"]).round(1).to_string())
