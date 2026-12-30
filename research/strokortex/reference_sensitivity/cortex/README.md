# Strokortex | Cortical reference sensitivity

This standalone workflow rebuilds the historical cortical contrasts from the 36 public files for [GSE334303](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334303). It extends them with a controlled comparison of four ways of choosing reference cells. The cohort was used for development. Batch and file-prefix holdouts measure technical transfer. Independent animal validation requires verified animal identities, and the reference cells here can carry other perturbations. The study-specific 12 historical performance criteria belong to a different benchmark.

## Reproduce from public matrices

Run from this directory with Python 3.13.7 in an isolated environment. The tested versions are pinned. The workflow uses one numerical worker, roughly 1.1 GB of compressed source matrices and under 1 GB for intermediate arrays. Reuse a single directory for all 36 GEO files or supply the two axis files per batch separately with `--axes PATH`. The downloader fetches missing public files and checks SHA-256 against `sources.json`. For local files omit `--download`. Use a fresh output directory for each fresh run.

```sh
python -m pip install -r requirements.txt
python -I -B -X utf8 prepare.py --data geo --download --out replay
python -I -B -X utf8 score.py --out replay
python -I -B -X utf8 verify.py --out replay --arrays
```

Run the first analysis command again with identical inputs to resume after interruption. It checks receipts for completed batches. The score command can also be launched while aggregation is running once `status.json` exists. Each batch is keyed by batch plus barcode. The paper-target mapping in `guide_map.tsv` maps Nsd3 to Whsc1l1 guide features. Assignment here follows the count thresholds in [the protocol](protocol.md) and the ledger retains the historical assignment-verification field. The analysis reconstructs memberships from counts.

The small included result tables can be verified without the input matrices or intermediate arrays.

```sh
python -I -B -X utf8 verify.py --out run
```

The local run used the already downloaded and hash-checked public files. The optional network downloader was not needed for that run. Archive the input matrix and index files separately for long-term preservation. Retain original line endings when comparing file hashes.

## Outputs

- `freeze.json` records the source data manifest, protocol, preprocessing code, forecast functions and historical numeric expectations before the new aggregates were computed. The scoring code hash is separately recorded in `score_receipt.json` immediately before scoring. These records document a development analysis, not independent preregistration.
- `full_units.csv` and `full_summary.csv` contain 135 eligible batch–target units for the other-guide comparison and 12 units for the single-target sensitivity check per grouping. Each row includes all 11 cyclic label shifts. `expected_definition.tsv` checks the original estimators and their selected scale after estimation.
- `support.csv` covers all 864 combinations of 12 batches, six markers and 12 targets. `marker_units.csv`, `marker_by_batch.csv` and `marker_summary.csv` contain the original shared and residual forecasts, nested gate, 11 direct and 11 gated shifts. `expected_mode.tsv` checks the original loss values. Subset selection retains the historical training and evaluation centers. Compare the native panels, 303 common units, and 246 units with identical evaluation panels.
- `controlled_by_marker_draw.csv` contains the held-out marker means for the fixed 303-unit panel summarized as prediction and zero losses. `controlled_by_batch.csv`, `controlled_by_draw.csv` and `controlled_summary.csv` provide equally weighted summaries. The same positive cells, training and evaluation target panels, and per-unit reference cell counts are held fixed across the four randomized arms. Reference selection varies. Every training arm is also evaluated against all four outcome definitions. `primary_contrasts.csv` reports joint minus uniform gain in percentage points and the relative changes of both absolute errors.
- `audit.json` checks historical predictions against the archived per-unit scores. `verify.py` independently computes explicit hierarchical weights from the output tables. With `--arrays`, it also calculates the squared norm of each forecast error using a Gram matrix of the saved profiles. This verifies fold membership and loss computation using a separate formula on the same inputs. The additional `posthoc_influence.csv` describes omission of one scored group at a time with all predictions kept fixed. Its range describes composition sensitivity.

## Observations from this development replay

The 12 source matrices comprised 127,639 barcodes, 95,558 passing RNA and guide criteria, and 45,421 assigned to exactly one marker with retained depth. Of 29,174 focal-guide assignments, 28,852 carried other detected guide features. The original pooled forecast reduced MSE by 53.57% and 57.02% relative to zero across batch and prefix holdout. Relative to the same-target forecast these reductions were 3.18% and 3.39%. The historical paired analysis recovered +55.25% and −13.19% on the common 303 units.

| Choice of equal-count references | Batch zero MSE | Batch model MSE | Batch gain | Range over 16 draws | Prefix gain |
|---|---:|---:|---:|---:|---:|
| Uniform | 0.005774 | 0.003042 | +47.32% | +42.09 to +51.22% | +53.86% |
| RNA depth | 0.001430 | 0.001403 | +1.93% | −6.19 to +8.03% | +6.24% |
| Other detected guide count | 0.001451 | 0.001319 | +9.07% | +2.81 to +13.25% | +11.38% |
| Both | 0.001009 | 0.001112 | −10.17% | −13.52 to −3.91% | −9.01% |

Each row uses the same reference rule for training and evaluation. With random selection the model improves on zero in 9 of 11 evaluable batches. Joint balancing yields improvement in 1 of 11. The primary change is −57.49 percentage points. Absolute prediction error falls by 63.44% and zero error falls by 82.52%. When a jointly balanced training forecast is kept fixed, its relative gain changes from +8.99% under random evaluation to −10.17% under joint evaluation. The direction persists under prefix holdout. Each reference rule changes the measured response itself.

Using all available other-guide references and all positives on the same target panel gives +55.21%, using the fixed positive subset with all references gives +54.55%, and equal-count random subsampling gives +47.32%. These values suggest that reducing reference counts alone accounts for only part of the change. Neither the post-treatment marker definitions nor matching disentangle technical from biological origins. The draw ranges describe sampling variability conditional on the observed cells. All cells and marker-level averages come from the same development screen.

The locally frozen run took 140.7 seconds for matrix preparation and 33.0 seconds for scoring. The additional Gram check took about two seconds. Transfer time from public servers is separate. All 1,764 unstratified historical checks agreed exactly. The largest error across 33,696 historical stratified losses was 2.26 × 10⁻¹⁷. The separate Gram check agreed within 2.69 × 10⁻¹⁷ over 32,116 losses. Omitting each scored batch in turn with predictions fixed yielded a change of −66.29 to −53.45 percentage points. The corresponding prefix range was −69.88 to −58.84 points.

