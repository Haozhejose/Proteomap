# Figure 2 — Construction and characterization of ProteoMAP

This directory contains Jupyter notebooks for the computational analyses associated with Figure 2 and related panels of Extended Data Figure 1. The notebooks cover molecular property distributions, protein corona characterization, protein category enrichment, and statistical associations between molecular descriptors and protein corona profiles.

## 1. System requirements

The following environment was recorded on the author's computer:

- Operating system: Windows (reported by Python as `Windows-10-10.0.22621-SP0`), 64-bit.
- Python: 3.11.7 (Anaconda distribution).
- Software dependencies: see [requirements.txt](requirements.txt) for recorded package versions.
- Hardware: the supplied notebooks use CPU-based analysis libraries and contain no explicit GPU or CUDA requirements.

The recorded environment has not yet been independently verified by a complete rerun of the cleaned notebooks. Compatibility with other operating systems has not been tested.

## 2. Installation

From an Anaconda Prompt or a terminal with Conda available, navigate to this directory and run:

```bash
conda create -n proteomap-fig2 python=3.11.7 -y
conda activate proteomap-fig2
python -m pip install -r requirements.txt
python -m ipykernel install --user --name proteomap-fig2 --display-name "Python (ProteoMAP Fig. 2)"
python -m notebook
```

Typical installation time: not yet measured for a fresh environment.

## 3. Notebooks and associated figure panels

| Notebook | Analysis | Associated figure panels |
| --- | --- | --- |
| [Bar chart.ipynb](Bar%20chart.ipynb) | Molecular property histogram (ring count), protein counts per pool, protein category distributions and one-sided Fisher's exact tests | Fig. 2b (ring count), 2d; related Extended Data Fig. 1 category analyses |
| [UMAP.ipynb](UMAP.ipynb) | Lipid chemical-space UMAP, protein abundance and detection-class UMAP, functional category projections, and molecular property UMAP (heavy atom count) | Fig. 2a (embedding preparation), 2e; related Extended Data Fig. 1 panels |
| [correlation.ipynb](correlation.ipynb) | Mantel test, distance correlation and permutation tests, distance matrix heatmaps, CCA, and exploratory associations in PCA- and UMAP-reduced spaces | Fig. 2i–k; Extended Data Fig. 1h–r |

The supplied versions of the bar chart and UMAP notebooks do not contain the complete code for every panel listed above. See Section 6 for the current scope and outstanding validation items.

## 4. Input data

The notebooks use analysis-ready CSV files. Place the required input files in the same directory as the notebooks, retaining the original filenames and column structure.

| File | Description |
| --- | --- |
| `Book1 - Copy.csv` | Lipid molecular descriptor table, including the `PDF_Name` grouping field and molecular property columns |
| `HH_LNProteomics_UMAP_whole protein.csv` | Whole-protein abundance table used for protein counts and the candidate initialization of the full protein table |
| `X_RD.csv` | RDKit molecular descriptor matrix indexed by sample ID |
| `LNP-PC.csv` | Protein corona feature matrix indexed by sample ID |
| `HH_LNProteomics_UMAP_<category>.csv` | Protein-category UMAP input tables, including a `PDF_Name` protein identifier column |
| `HH_LNProteomics_UMAP_<category>_count.csv` | Protein-category abundance tables used for detection counts and enrichment analysis |

The supplied category-analysis code references the following exact category names: `immunity`, `coagulation`, `complement`, `acute phase` and, for the UMAP notebook only, `lipoprotein`. The count-table analysis references the first four categories. Do not substitute files from other protein categories without verifying the corresponding analysis code. The original ordering of the category UMAP inputs must be retained because some protein selections are position-based.

For the structure–corona association notebook, sample identifiers must be unique and the descriptor and protein corona matrices must correspond to the same pool-level samples. The mutual information sections additionally check that the original sample order matches.

## 5. Running the notebooks and expected outputs

Open each notebook in Jupyter, select the `Python (ProteoMAP Fig. 2)` kernel, and use **Restart Kernel and Run All Cells**. The notebooks are intended to be run separately, with cells executed sequentially within each notebook.

The notebooks create an `outputs/` directory and save PDF figures there. Examples of expected outputs include:

- Molecular property histograms and ranked protein counts.
- Protein category distributions and enrichment plots, and protein UMAP projections.
- Mantel scatter plots and permutation null distributions, distance matrix heatmaps, distance correlation plots, CCA biplots, and reduced-space association heatmaps.

Typical notebook runtime: not yet measured in the recorded environment. Runtime depends on input dimensions, hardware and the number of permutation iterations.

To analyze user-provided data, supply CSV files with the same column structure, identifier conventions and expected numeric fields as the relevant original inputs. The notebooks use precomputed descriptors; they do not calculate RDKit descriptors from SMILES.

## 6. Scope and verification status

These notebooks were cleaned from the original research notebooks. Historical execution outputs were removed. The cleaned versions have not yet been fully rerun with the original input files to verify agreement with the manuscript.

Before treating this directory as a complete reproduction package, the following items must be resolved:

- Locate or verify the original code for the remaining molecular property histograms and the final Fig. 2a scatter plot. The supplied examples cover ring count and heavy atom count.
- Verify the functional-category code and inputs corresponding to the main-text Fig. 2f–g (transport, cell adhesion, endocytosis and inflammatory response), which are distinct from the categories in the supplied notebooks.
- Confirm the original `df_full` input and the UMAP parameters against the final manuscript. The UMAP notebook includes a clearly marked candidate initialization that requires verification.
- Rerun the correlation notebook and verify the numerical results, permutation reporting and figure labels against the manuscript.

These items are not represented as completed or independently verified analyses.
