# Figure 4 — LNP organ-targeting analysis

This directory contains cleaned copies of the original analysis notebooks associated with Figure 4 and related Extended Data figures of the ProteoMAP study. The notebooks document internal model benchmarking, differential protein analysis, association statistics and selected visualizations. They are not a complete reproduction of all Figure 4 panels.

## Notebooks

| Notebook | Analysis | Figure association |
| --- | --- | --- |
| `model_selection.ipynb` | Comparison of eight regression algorithms, internal holdout evaluation, five-fold cross-validation and a separate linear-regression out-of-fold analysis | Fig. 4b, d, g, k–m and related Extended Data model comparisons (analysis framework; supplied example is liver) |
| `model_dataset_visualization.ipynb` | Dot plot of recorded squared Pearson correlations (CORR2) and negative log10 P values | Fig. 4b, g, k (plotting draft; exact tissue and panel to be verified) |
| `volcano_plot.ipynb` | Log2 fold changes, Welch's t-tests, protein prevalence, Pearson associations and selected visualizations | Related Extended Data protein analyses (supplied example is liver) |
| `external_rank_visualization.ipynb` | Circular visualization of recorded ranks and ranking errors | Fig. 4e, i, n (plotting draft; exact dataset and panel to be verified) |

## Input data

The current notebooks read the following CSV files using local relative paths. The filenames below match the code as supplied.

| File | Description / expected format |
| --- | --- |
| `Avg.csv` | Pool-level assay table; contains the `Avg` index column and the `Liver` response column used by the current example |
| `X_RD+Mor+PC.csv` | Precomputed feature matrix; the optional `Label` column is dropped before numerical analysis |
| `Liver targeting_top10_volcano.csv` | Protein abundance table; `PDF_Name` encodes the high (1) and low (0) groups, with one numeric abundance column per protein |
| `X_Mor+PC.csv` | Precomputed table containing the named columns used in the association analysis |
| `Enriched protein.csv` | Input table for the association scatter plot; the current example uses `Apob` and `Liver` |

The two plotting-only notebooks use arrays already embedded in their source code and do not require additional input CSV files. Their provenance must be checked against the corresponding manuscript source data.

The model notebook uses positional sample alignment. The response and feature tables must have the same sample order and number of observations; verify their identifiers against the original records before execution. Do not reorder one table independently of the other.

## System requirements

- Python 3.11.7 (Anaconda, 64-bit), as recorded in the notebook metadata and reported local environment.
- Reported local operating system: Windows, build 22621 (64-bit).
- A standard CPU-based computer; the supplied notebooks contain no explicit GPU requirement.
- Python dependencies are listed in `requirements.txt`. Pinned versions are taken from the previously reported analysis environment. The original `statsmodels` and `plotly` versions have not yet been confirmed.
- Arial is used for some plots. Font substitution on systems without Arial may alter figure appearance.
- GraphPad Prism 10 was used for selected manuscript plots. It is not required to execute the supplied Python notebooks.

## Installation

From an Anaconda Prompt, navigate to the directory containing this README and run:

```bash
conda create -n proteomap-fig4 python=3.11.7 -y
conda activate proteomap-fig4
python -m pip install -r requirements.txt
```

Installation time has not yet been measured in a fresh environment.

## Running the notebooks

Place the required input files in the same directory as the notebooks. Launch Jupyter from that directory:

```bash
jupyter notebook
```

Select the configured Python environment, open the relevant notebook, restart its kernel and run its cells in order. Each notebook can be opened independently; the association and Sankey sections of `volcano_plot.ipynb` share an intermediate output and must be executed in order. Files written by the notebooks are stored in `outputs/`.

## Expected outputs

| Notebook | Outputs |
| --- | --- |
| `model_selection.ipynb` | `cv_metrics.csv`, `holdout_metrics.csv`, `lr_oof_predictions.csv`, `lr_oof_scatter.pdf` |
| `model_dataset_visualization.ipynb` | `benchmark_dotplot.pdf` |
| `volcano_plot.ipynb` | `volcano_full_table.csv`, `volcano.pdf`, `protein_prevalence.csv`, `protein_prevalence.pdf`, `pearson_nlog10p_matrix.csv`, `sankey.html`, `protein_association_scatter.pdf` |
| `external_rank_visualization.ipynb` | `rank_plot_draft.pdf` |

Selected manuscript figures were prepared in GraphPad Prism by importing numerical results from the analyses. The notebooks therefore do not attempt to recreate every final figure's graphical formatting. The corresponding plotting values should be retained with the manuscript source data.

## Scope and verification status

The supplied model notebook represents the historical liver example. Its scaler is fitted before splitting, and the holdout, training-subset cross-validation and all-sample out-of-fold analyses are distinct evaluations. These are preserved for transparency and must not be interpreted as independently validated, leakage-free results. CORR2 is squared Pearson correlation, not the coefficient of determination (R²).

The differential protein notebook retains the historical fold-change-only positive-hit rule and positive-fold-change plotting filter. No multiple-testing correction is implemented in that draft. The hit criteria, correlation confidence intervals and the Sankey display weights require reconciliation with the final manuscript before submission. See `CLEANUP_NOTES.md` for additional details, if included.

The current collection does not include the complete upstream feature-construction workflow, external prediction and evaluation, prediction-dispersion model selection or SHAP analysis. The embedded plotting values are not a substitute for those analyses. A full computational reproduction of Figure 4 is therefore not claimed.

The cleaned notebooks have undergone syntax and notebook-format checks as reported in the cleanup notes. Fresh installation, execution with the original input data, correspondence to the final manuscript and typical runtime remain to be verified. No installation or execution time is asserted until measured.
