# Figure 3 — mRNA transfection potency prediction (Peña et al.)

This directory contains a Jupyter notebook for comparing mRNA transfection potency (mTP) prediction using RDKit molecular descriptors (RD) alone and RDKit descriptors combined with protein corona features (RD+PC). The dataset is labelled Álvaro Peña et al., Communications Chemistry (2025), in the original analysis notebook.

## Files and input data

| File | Description |
| --- | --- |
| `Molecular_descriptor.ipynb` | Fixed-configuration five-fold cross-validation, performance evaluation and visualization |
| `ABC_RD.csv` | Analysis-ready RDKit molecular descriptor matrix |
| `ABC_RD_PC_dcor.csv` | Analysis-ready RDKit and protein corona feature matrix |
| `mTP.csv` | Experimental mTP outcomes, using the `ID` and `log` columns |
| `requirements.txt` | Python package dependencies |

The two feature tables must contain an identifier column named `ABC_Combo` or `ID`, followed by numeric feature columns. The notebook matches records by ID and checks that both feature sets contain the same matched samples. The input features and outcomes must be finite. Keep the original sample ordering to reproduce historical fold assignments.

## System requirements

- Python 3.11.7 (Anaconda, 64-bit).
- Reported local operating system: Windows, build 22621, 64-bit.
- A standard CPU-based computer; the notebook does not explicitly require a GPU.
- Python dependencies are listed in `requirements.txt`. The pinned versions are from the reported local analysis environment and have not been independently verified for this notebook. The original `statsmodels` version remains to be confirmed.

## Installation

From an Anaconda Prompt, navigate to this directory and run:

```bash
conda create -n proteomap-fig3 python=3.11.7 -y
conda activate proteomap-fig3
python -m pip install -r requirements.txt
```

## Running the analysis

Place the three input CSV files in the same directory as the notebook. Launch Jupyter Notebook from this directory:

```bash
jupyter notebook
```

Open `Molecular_descriptor.ipynb`, select the Python environment created above, restart the kernel and run all cells in order.

The notebook evaluates both feature sets using `GradientBoostingRegressor` with shared five-fold cross-validation splits. Standardization is fitted separately within each training fold. The fixed configuration is recorded in the notebook (`n_estimators=500`, `learning_rate=0.1`, `max_depth=3`, `min_samples_leaf=2`, `subsample=1.0`, `max_features=None`, `min_samples_split=6`, model seed 155 and fold seed 25).

To evaluate another analysis-ready dataset, supply feature and outcome tables with the same input schema and update the input filenames and dataset title in the notebook as needed.

## Expected outputs

The notebook creates an `outputs/` directory containing:

| Output | Description |
| --- | --- |
| `fold_metrics.csv` | Fold-level RMSE, MAE, R² and Pearson correlation |
| `cv_summary.csv` | Mean and standard deviation of the metrics across folds |
| `oof_predictions_RD.csv`, `oof_predictions_RD+PC.csv` | Out-of-fold predictions with sample IDs and fold assignments |
| `observed_predicted_RD.pdf`, `observed_predicted_RD+PC.pdf` | Observed versus predicted mTP plots |
| `sqrt_errors_RD.csv`, `sqrt_errors_RD+PC.csv` | Square root of absolute per-sample prediction errors |
| `sqrt_error_distribution.pdf` | Comparison of the prediction error distributions |

## Scope and reproducibility

This notebook starts from precomputed feature matrices; it does not reproduce upstream molecular descriptor calculation or protein corona feature construction. The fixed model and fold settings were selected in the original exploratory analyses, which included hyperparameter and random-seed searches. Those searches are not repeated here, and the resulting cross-validation scores should not be interpreted as independent validation of model selection. The original selection procedure and records should be retained and documented separately.

The notebook has been checked for syntax and notebook format. Installation, numerical reproduction and execution time have not yet been verified with the original input CSV files.
