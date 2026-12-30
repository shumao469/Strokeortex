# Mouse cortical CRISPRi reference sensitivity

The [GSE343291 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE343291) and [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13682713/) describe independent groups of mice with bulk RNA profiling of sorted excitatory cortical neurons. The two [GEO count files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343291/suppl/) have 55,416 distinct Ensembl rows each. Each group has four samples. All 36 columns match unique GEO samples and BioSamples by explicit column names. The authors describe separate animal groups. This analysis treats each library as one animal-level observation and makes no assumptions of shared animal identity, paired littermates or pairing by replicate number. The time labels follow the public study. mCherry is the separate Klf9, Klf13 and combined Klf9/13 experiment. These panels differ in reporter and preparation.

## Reproduction

Run `python -I -B run.py` with NumPy from this directory. Python 3.13.7 and NumPy 2.5.5 were used here. The manuscript and its figures are separate. The first run retrieved the counts after the timestamped analysis plan in [freeze.json](freeze.json). Subsequent runs verify the protocol hash, ../GSE343291_design.txt and each source hash. Missing count archives are fetched from GEO. [sample_map.csv](sample_map.csv) links columns, batches, treatment, GSM and BioSample. The file [splits.csv](splits.csv) retains each score and exact sample assignment, [scores.csv](scores.csv) contains the complete results and [check.json](check.json) records computation time and the independent calculation from Gram matrices. Comparing two calculations checks arithmetic. Both calculations use the same study and folds.

## Results

Each fit holds out one whole sample from every arm, including Scramble, and uses three other samples per arm for estimation. All assignments are enumerated. Different assignments reuse samples, so the biological sample size stays at four per arm. The loss is mean squared error over all supplied genes in log1p counts per 10,000. Positive gain indicates lower error than a zero change forecast.

| Panel, reference | Assignments | Zero MSE | Pooled MSE | Same-intervention MSE | Pooled gain | Same gain |
|---|---:|---:|---:|---:|---:|---:|
| mCherry, Scramble | 256 | 0.00160802 | 0.00156032 | 0.00149082 | 2.97% | 7.29% |
| mCherry, other interventions | 256 | 0.00083846 | 0.00083846 | 0.00068209 | 0.00% | 18.65% |
| GFP P20, Scramble | 64 | 0.00222434 | 0.00203871 | 0.00176320 | 8.35% | 20.73% |
| GFP P20, other intervention | 64 | 0.00309453 | 0.00309453 | 0.00199250 | 0.00% | 35.61% |
| GFP P10, Scramble | 16 | 0.00340410 | 0.00338037 | 0.00338037 | 0.70% | 0.70% |

Among single interventions in the mCherry experiment, Klf9 same-intervention gain changes from 13.93% to −3.06% across the two reference definitions, and Klf13 changes from 8.28% to 20.48%. Combined Klf9/13 changes from −0.51% to 29.10%. In the P20 GFP panel, Klf6/7 and Klf9/13 yield 16.48% and 24.51% against Scramble, respectively. Their contrasts against one another are negatives of each other, giving the same squared error. P10 GFP contains only one intervention and its control.

The other-intervention comparator creates a closed panel of equally weighted contrasts. Their average is exactly zero by construction. This explains all pooled zero gains under that definition. The nontrivial observation concerns how the same-intervention forecast and the zero forecast change together under different outcome definitions. With the mCherry panel both losses fall. With GFP P20 both rise even though the percentage gain rises.

## Batch diagnostics

The mCherry singles have three samples in batch 2 and one in batch 3, whereas the combined intervention and Scramble have three in batch 1 and one in batch 3. A complete whole-batch holdout is possible only for batch 3. Training on batches 1 and 2 and evaluating batch 3 gives pooled and same-intervention gains of −120.10% and −136.07% against Scramble. Treatment and batch are confounded in this training set. GFP P20 supports two reciprocal whole-batch tests with gains of −16.04% and 4.28%, respectively. Within its batch 4 alone, pooled and same-intervention gains are 4.77% and 6.56%. GFP P10 within batch 4 gives −20.36%, compared with 10.11% across the two reciprocal whole-batch folds. Whole-batch tests estimate means over all held animals in each arm, while the primary assignments use one animal per arm. These are distinct estimands.

The study adds a cross-animal example with a different assay and strong batch sensitivity. It provides no direct estimate of the original 1% gate, same-animal guide effects, target generalization to unseen interventions or stroke efficacy.
