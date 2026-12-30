# Measured-response retrieval with genuine Scramble queries

This supplementary development study uses the [GSE343291](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE343291) public mouse cortical bulk counts and the matched sample map from the parent analysis. It asks whether a measured transcriptome contrast identifies its intervention class. It does not predict an RNA response before treatment. Keep mCherry and GFP P20 separate. Each experiment has four distinct Scramble samples. The two panels contain 12 and 8 treated samples, respectively. The calculations have many more assignments than biological samples.

## Main findings

Each split leaves one treated library per arm out. Training uses a Scramble baseline and a separate Scramble calibration query. The evaluation set uses two more Scramble samples as the shared reference and genuine negative query. The threshold is the largest calibration score across candidate labels. The 55,412-coordinate primary analysis masks all four focal Klf genes after normalization. All 55,416 original coordinates are retained in a sensitivity analysis. The scores below average dependent assignments over the full dictionary.

| Panel | Candidate interventions | Top-1 before abstention | Known coverage | Correct and accepted / all known | Scramble acceptance |
| --- | ---: | ---: | ---: | ---: | ---: |
| mCherry | 3 | 68.75% | 26.02% | 18.06% | 16.67% |
| GFP P20 | 2 | 100.00% | 53.26% | 53.26% | 7.55% |

When excluded entirely from the dictionary, the acceptance fractions were 29.88%, 19.92% and 21.03% for Klf9, Klf13 and Klf9/13 in mCherry. In GFP P20 they were 4.69% for Klf6/7 and 8.07% for Klf9/13. Each GFP omission leaves a single available class, so rank accuracy on remaining labels is trivial. Combination labels may share biological targets with the other interventions. Rejection and label retrieval are separate questions.

Every split has only one independent training-negative query. The empirical false-acceptance resolution is 100 percentage points. Even under exchangeability the smallest calibration rank p-value is one half. These data cannot validate a 5% threshold. Changing the training reference to the two-control mean and the cutoff to the maximum over the corresponding pair in both orientations gave real negative acceptance of 20.05% and 33.85%. This sensitivity can be less selective even though the maximum of two scores is used, because the training contrasts themselves change.

The same-batch evaluation sensitivity is in summary.csv. Fewer distinct samples contribute, with six mCherry and eight GFP P20 treated libraries and three negative queries per panel. This restriction does not address confounding in the training side. The closed-library batch-conditioned label check below addresses a related question under a different assumption.

## Exploratory control after observing the main scores

The secondary [conditional permutation plan](permutation_protocol.md) was fixed after inspecting the primary results. It enumerates all distinct reallocations of treatment labels within batch while holding fixed the number of samples per intervention in each batch and all control identities. Each assignment regenerates templates. Unthresholded top-1 accuracy is recomputed over all whole-sample assignments using a separate Gram calculation. The observed scores match those above.

| Panel | Mean over assignments | At least observed | Conditional tail | Holm across two |
| --- | ---: | ---: | ---: | ---: |
| mCherry | 44.73% | 2 / 120 | 0.0167 | 0.0333 |
| GFP P20 | 49.87% | 1 / 30 | 0.0333 | 0.0333 |

Interpret these comparisons descriptively. The conditional test assumes treatment-label exchangeability within batch. Some mCherry interventions lack overlap in individual batches. A conditional tail measures label discrimination in the observed bulk experiment and cannot establish prospective rejection calibration, cross-study transfer, disease relevance or the 12 original model gates.

## Reproduction

The frozen inputs are the two compressed public tables and sample_map.csv placed in the parent directory by its workflow. Use Python 3.13.7 with NumPy 2.5.5, one numeric thread and the original freeze receipts. Run in a fresh copy without the complete directory.

```sh
python -B -I run.py run complete
python -B -I verify.py complete
python -B -I permutation.py run
```

The first computation took 8.58 s. Direct gene vectors and quadratic forms agreed to 3.97e-13. The second computation took 1.30 s and independently checked 152 summary groups, split disjointness, full candidate counts and threshold decisions. The third took 0.90 s. The final tables are complete/summary.csv, by_arm.csv, by_library.csv and decisions.csv.gz. Negative means real Scramble. Unknown means a deliberately omitted intervention. Permutation results are in complete/permutation.csv and complete/permutation_summary.csv. The original manuscript and plots are separate.
