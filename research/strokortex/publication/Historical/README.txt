Strokortex | Figure source data

Run python recalculate.py from the extracted archive to reproduce the headline gains, MSE ratios, original decisions and selected medians from the supplied tables. The script uses Python 3 and the standard library. verified_values.txt gives the expected output. The tables contain development and exploratory results. Gain is 100 times one minus model MSE divided by reference MSE. Percentages in the manuscript use rounded values. Individual figure axes specify any multipliers.

Figure 1    cortex/03b and 03d for the unscaled pooled comparison, 03c for shared magnitude, 03a for cyclic comparisons. The legacy 03 summary includes alternate calibrated quantities for the single-target analysis. Use 03d for panel D.
Figure 2    cortex/02g for the 303 common units and 246 fixed evaluation-panel units, 02b for batch results, 02e for group omissions, 02a and 02f for support and unit records.
Figure 3    atlas/01_gate12 and 01e–f for historical comparisons. The 01a–c files retain the individual model and mouse or target results.
Figure 4    atlas/amplitude_direction. A zero-length vector has an undefined direction.
Figure 5    atlas/05 tables for losses and composition sensitivity, 04c for shared estimates and 07b for matched directional comparisons.
Figure S1   atlas/06 tables, assessed, risk_coverage and all_v12_arms.
Figure S2   processes/ contains gene sets, pair summaries, composition and deletion results. The P values include Holm adjustment.
Figure S3   atlas/04g and 04h identify control estimates and randomisations. See cortex/02c for residual shifts.
Figure S4   technical/First_fold_targets and series_by_class.
Figure S5   technical/series, series_macro, Sensitivity and unmasked_by_shard.
CD8 context cd8/scores and contrasts. The reported comparison uses task A and subset fixed.
References  bibliography/references.tsv contains the manuscript order, metadata identifiers and preprint status.
Chart data  charts/chart_data.json preserves the numerical drawing inputs for the first eight figures in original order.

The script checks arithmetic from archived predictions and loss summaries. The figure data preserve observations at their original biological or technical grouping. The code for the underlying animal–target benchmark is linked in the main manuscript.
