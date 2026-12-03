# Figures 3 and 4 review materials

Figure numbering follows the manuscript. Figure 3 covers mRNA transfection potency (mTP). Figure 4 covers in vivo organ targeting. PC denotes protein corona features, MD denotes molecular descriptors, RD denotes RDKit descriptors, Mor denotes Mordred descriptors, and LR denotes linear regression.

## Recalculate and redraw

The commands below were verified with Python 3.11.7. Run them from the repository root.

```bash
python -m pip install scipy==1.14.1 matplotlib==3.8.0
python figure-review/reproduce.py --output figure-review-output
```

The script recalculates two-sided Pearson correlations, checks them against the precision of the displayed values, and writes `correlations.csv`, five scatter plots, and three model-comparison bubble plots. The absolute rank errors for the three external-validation cohorts are saved in `rank_errors.csv`. This workflow starts with fixed observations and archived scores.

## Panel index

| Panel | Analysis | Materials available here |
| --- | --- | --- |
| 3a, 3d | Workflow schematics | See the manuscript illustrations |
| 3b–c | Paired comparison of MD and MD+PC across D1–D12 | Reported P values. The final per-dataset R² and RMSE inputs and paired-test specification still need verification. |
| 3e | Association of MRC2 abundance with mTP in D1 and D2 | Plot-ready pairs and executable correlation analysis |
| 3f, 3h–i | Cellular validation | See the manuscript panels. Replicate-level source tables are outside this package. |
| 3g | MRC2-centered STRING network | Displayed MRC2-to-partner edge scores |
| 4a | Workflow schematic | See the manuscript illustration |
| 4b, 4g, 4k | Liver, spleen, and lung model-comparison bubble plots | Archived plot inputs and executable plotting code for all 56 feature/model pairs per organ |
| 4c | Liver coefficients of variation | Final panel inputs still need verification |
| 4h | Spleen coefficients of variation | Archived bar values |
| 4d, 4m | Liver and lung observed-versus-predicted values | Displayed Pearson r and P values. Point-level inputs still need verification. |
| 4e, 4i, 4n | External validation on the first displayed liver, spleen, and lung dataset | Plot-ready ranks and executable correlation and rank-error analysis |
| 4f, 4j, 4o | External benchmark heatmaps | Displayed Pearson r and AUROC values at the precision shown in the manuscript figures |
| 4l | Lung feature/model comparison using R² | Final panel inputs still need verification |

## Data files

- `plot_points.csv` contains paired plot coordinates. For Figure 3e, `x` is the MRC2 abundance on the archived analysis scale and `y` is relative mTP. For Figures 4e, 4i, and 4n, `x` and `y` are the archived predicted and observed ranks. Dataset numbering restarts for each panel. Rows carry only panel coordinates. [Plot points](plot_points.csv)
- `reported_metrics.csv` records figure annotations and heatmap values. `metric` distinguishes Pearson `r`, its square `pearson_r_squared`, `auroc`, and `p_value`. Squared correlation and the predictive R² in Figure 4l have different definitions. The `displayed_value` column retains the published precision. [Reported metrics](reported_metrics.csv)
- `model_benchmarks.csv` records archived model comparisons. Bubble size encodes squared Pearson correlation (`pearson_r_squared`) and color encodes the negative base-10 log P value (`neg_log10_p`). Figure 4h rows have a `coefficient_of_variation` value on the archived workbook scale. [Model benchmarks](model_benchmarks.csv)
- `mrc2_edges.csv` contains the displayed MRC2-to-partner STRING scores. Each row is one undirected association. [MRC2 edges](mrc2_edges.csv)

Figure 3e coordinates come from the archived D1 and D2 correlation tables. Figure 4e and 4n ranks come from the archived external-validation result tables, and Figure 4i ranks come from the archived plotting notebook. Figure 3g scores were checked against the archived STRING export. Figures 4b, 4g, and 4k use arrays from the organ-specific plotting notebooks, whose archived renders were checked against the manuscript. Figure 4h uses the spleen model performance workbook. Heatmap values were transcribed from the manuscript panels. The re-created plots use a common layout for review.
