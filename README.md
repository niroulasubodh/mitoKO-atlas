# [Mito Translation Silencing Atlas](https://niroulasubodh.github.io/mitoKO-atlas/)

How silencing the translation of single mitochondrial mRNAs changes the transcriptome of HEK293T cells (48 h), with a separate COX1 proteomics time course (8–72 h).

This is a reanalysis of [GEO GSE292101](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292101), from Cruz-Zaragoza et al., *Silencing mitochondrial gene expression in living cells*, Science 389, eadr3498 (2025). The study silences translation; it does not knock out genes. These results are not the authors' published analysis.

## Contents

| Path | Purpose |
|---|---|
| `scripts/01_quality_check.py` | Sequencing depth, sample correlations and PCA |
| `scripts/02_differential_expression.py` | PyDESeq2, each target vs `Cneg`, design `~rep+condition` |
| `scripts/03_proteomics.py` | COX1-KD vs `Cneg` at five times, replicate-adjusted moderated t-tests on log2 LFQ |
| `scripts/mito_ridge.py` | Experimental ridge baseline for perturbation prediction (tested on synthetic data only; not used for these results) |
| `docs/index.html` | The interactive webpage |
| `docs/data.json` | Results shown by the webpage |
| `docs/proteomics.html` | Separate COX1 proteomics page, linked from the RNA-seq atlas |
| `docs/proteomics.json` | Protein changes, adjusted p-values, sample QC, and optional RNA matches |
| `docs/PXD061876_DE_proteins.csv` | Full downloadable protein results, also written under `results/` |
| `results/PXD061876_sample_qc.csv` | Sample coverage and median log2 LFQ |
| `pixi.toml` | Python version, packages, and runnable tasks |
| `pixi.lock` | Exact resolved dependency versions for supported platforms |

## Run

Install [Pixi](https://pixi.sh/latest/installation/), then run from the project directory:

```bash
pixi install --locked
```

Pixi manages Python 3.13 and the project packages in `.pixi/`. The environment supports
Apple Silicon macOS and x86-64 Linux. Commit `pixi.toml` and `pixi.lock`; `.pixi/` is
ignored by Git. No manual environment activation is needed when using `pixi run`.

Download the raw gene count file from GSE292101 and save it as
`data/GSE292101_Raw_gene_counts.txt` (create `data/` if needed), then:

```bash
pixi run qc
pixi run de
```

`qc` prints sample quality checks. `de` fits the differential-expression model and
overwrites these generated files when it finishes:

- `docs/data.json`: fold changes and adjusted p-values loaded by the webpage.
- `results/GSE292101_DE_results.csv`: the full results table.

The analysis uses four worker CPUs by default and may take a while. To use fewer,
run `pixi run de --n-cpus 2` instead. Wait for the script to print the output paths
before previewing or publishing the new results. Do not edit `docs/data.json` by hand.

If you prefer to activate the environment first:

```bash
pixi shell
python scripts/01_quality_check.py data/GSE292101_Raw_gene_counts.txt
python scripts/02_differential_expression.py data/GSE292101_Raw_gene_counts.txt --n-cpus 4
```

Use `exit` to leave the activated shell. These Python commands are equivalent to
the `pixi run qc` and `pixi run de` tasks; you only need to run the analysis once.

These tasks use `data/GSE292101_Raw_gene_counts.txt`. For another input path, run
`pixi run python scripts/01_quality_check.py /path/to/counts.txt` or
`pixi run python scripts/02_differential_expression.py /path/to/counts.txt`.

To view the webpage locally:

```bash
pixi run serve
```

Then open http://localhost:8000.

The page automatically fetches `data.json` from the same folder. Preview through
the local server rather than opening `docs/index.html` directly. Visitors to the
published page need only a browser; Python, Pixi, and the raw count file are needed
only to regenerate the results. Visitors can also load their own CSV or TSV results
using the page's file selector.

## COX1 proteomics

Save the MaxQuant files from [PRIDE PXD061876](https://www.ebi.ac.uk/pride/archive/projects/PXD061876)
under `data/MaxQ_txt_COX1-KD/`, then run:

```bash
pixi run proteomics
pixi run serve
```

Open http://localhost:8000/proteomics.html, or follow **Proteomics · COX1 time course**
from the RNA-seq page. Only COX1 is currently included as a knockdown target;
the plots cover protein abundance changes across the measured proteome.
The page includes a time selector, volcano plots, significant changes, searchable
protein trajectories, sample QC, CSV/JSON downloads, and RNA vs protein at 48 h.
A proteomics-only selector switches between adjusted p-values (FDR, the default)
and exploratory raw p-values at the same 0.05 threshold. It updates all significance
counts, plots, table labels, and protein markers. Raw p-values are uncorrected for
multiple testing; excluded proteins remain excluded in both views.

The analysis reads `proteinGroups.txt` (the other MaxQuant files are retained as
source data). It removes contaminants, reverse hits and site-only identifications;
treats zero LFQ intensities as missing; and fits `log2(LFQ) ~ replicate + condition`
separately at 8, 16, 24, 48 and 72 h. No missing values are imputed. A protein group
needs at least three measurements per condition and an estimable model.
Residual variances are moderated using an empirical Bayes method in Python
(limma-style, not the limma package), with Benjamini–Hochberg correction within
each time point. Positive log2FC means higher abundance after COX1 silencing.

Run `pixi run de` before `pixi run proteomics` to include the optional COX1 RNA
comparison. RNA symbols with multiple results are excluded from matching.
Protein groups use the first reported gene symbol, with accession suffixes for
repeated symbols. Whole-cell RNA and mitochondria-enriched protein are separate
assays; their fold changes should be interpreted in that context.

The supplied data yield 3,829–3,993 tested protein groups per time point. At
adjusted p < 0.05, nine groups change at 72 h (two up, seven down); none pass
that threshold earlier. This does not establish an absence of earlier effects.
Results are an independent abundance reanalysis, not the authors' analysis or a
direct measurement of translation rates.

The task regenerates both protein CSV copies, the sample QC CSV, and
`docs/proteomics.json`. Keep the HTML, JSON and downloadable CSV together when
publishing `docs/`. The raw MaxQuant files are not needed by visitors.
For another input path, use `pixi run python scripts/03_proteomics.py /path/to/proteinGroups.txt`.
Statistical regression checks run with `pixi run python -m unittest discover -s tests -v`.

## Publish on GitHub Pages

After generating the results and checking the local preview, stop the server with
Ctrl+C and commit the project and webpage files:

```bash
git add .gitignore README.md pixi.toml pixi.lock scripts/ docs/
git commit -m "Publish atlas webpage and generated data"
git push -u origin main
```

In the repository's **Settings → Pages**, select **Deploy from a branch**, choose
the **main** branch and **/docs** folder, and click **Save**. See the
[GitHub Pages instructions](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site).
Once deployment succeeds, open
[Mito Translation Silencing Atlas](https://niroulasubodh.github.io/mitoKO-atlas/).

GitHub Pages serves `docs/index.html` and `docs/data.json` together. For later data
updates, rerun `pixi run de`, preview the page, then commit and push the updated
`docs/data.json`. The raw counts and `results/` CSV are not required for the hosted
page; optionally commit the CSV if you want the full results in the repository.

## Limitations

- All targets share the same four controls, which by itself pushes correlations between targets toward about 0.5.
- Replicates 1-2 differ clearly from 3-4; replicate is included in the model.
- One cell line; RNA-seq has one time point, and COX1 proteomics has five.
- 11 targets are too few to train a model that predicts new perturbations.

## Ridge baseline

`scripts/mito_ridge.py` expects a perturbation pseudobulk `.h5ad` file (such as Replogle et al. 2022) and `Human.MitoCarta3.0.xls`. Run `pixi run ridge-demo` to check that it works.
