# [Mito Translation Silencing Atlas](https://niroulasubodh.github.io/mitoKO-atlas/)

How silencing the translation of single mitochondrial mRNAs changes the transcriptome of HEK293T cells (48 h).

This is a reanalysis of [GEO GSE292101](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292101), from Cruz-Zaragoza et al., *Silencing mitochondrial gene expression in living cells*, Science 389, eadr3498 (2025). The study silences translation; it does not knock out genes. These results are not the authors' published analysis.

## Contents

| Path | Purpose |
|---|---|
| `scripts/01_quality_check.py` | Sequencing depth, sample correlations and PCA |
| `scripts/02_differential_expression.py` | PyDESeq2, each target vs `Cneg`, design `~rep+condition` |
| `scripts/mito_ridge.py` | Experimental ridge baseline for perturbation prediction (tested on synthetic data only; not used for these results) |
| `docs/index.html` | The interactive webpage |
| `docs/data.json` | Results shown by the webpage |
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
- One cell line and one time point.
- 11 targets are too few to train a model that predicts new perturbations.

## Ridge baseline

`scripts/mito_ridge.py` expects a perturbation pseudobulk `.h5ad` file (such as Replogle et al. 2022) and `Human.MitoCarta3.0.xls`. Run `pixi run ridge-demo` to check that it works.
