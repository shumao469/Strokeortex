# Target recognition and selective retrieval

This development study asks whether a measured RNA response can identify its intervention in a different mouse. The original 12 comparisons and 1% gate remain unchanged. Neither the frozen external cohort nor manuscripts or figures were accessed by these scripts.

The primary protocol is in [protocol.md](protocol.md) and its pre-run hashes are in [freeze.json](freeze.json). Only [complete](complete) contains final results. An initial Windows status-file lock interrupted an identical first run before completion. The final run used the original frozen code and a fresh destination.

## Run

Python 3.13.7 and NumPy 2.5.5 were used, with one numeric thread. Supply three exact authorized files from the historical training release. Hashes are enforced. The original data owner controls access to the restricted RNA input, which is omitted from this package. The prior point of entry is the released TRAIN pseudobulk, with no raw single-cell reconstruction. The first two files are the row manifest with mouse, label, control half and fold indices, and the full indexed gene table. Use a fresh destination for each run. Keep the distributed freeze receipt.

```sh
python -B -I run.py run --keys train_keys.csv --genes all_RNA_genes.csv --rna restricted_training_RNA.npz --out replay
python -B -I verify.py replay train_keys.csv all_RNA_genes.csv restricted_training_RNA.npz
```

The scored run took 30.12 seconds and independent checks took 6.90 seconds. Runtime depends on disk activity. The audit recomputes the 5,544 complete candidate score vectors from direct gene-space calculations and the 400 inner cutoffs from calibration records. Maximum absolute discrepancy was 2.78e-16. All 484 observed summary groups had concordant denominators and counts.

## Findings

Of 462 contrasts, 2 safety observations from 2 mice were set aside. Across seven mouse holdouts, 453 ordinary responses had a corresponding target in training. Another seven had none. The closed dictionary had a mean of 152.9 candidate labels over supported queries. The open experiment held out an entire target panel. Known and unknown roles involve the same query pool under different dictionaries, so their counts must remain separate.

| Model | Closed top-1 / 453 | Mean shuffled top-1 | Known accepted / 453 | Correct and accepted / 453 | Unknown accepted / 460 | Mean candidates if accepted (known) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Target mean cosine | 3 | 0.56% | 24 | 1 | 34 | 1.46 |
| Training-centered cosine | 3 | 0.63% | 23 | 0 | 33 | 1.48 |
| Nearest exemplar | 1 | 0.74% | 29 | 1 | 41 | 1.41 |
| Kernel ridge | 6 | 0.82% | 17 | 0 | 27 | 1.00 |

The primary raw cosine rule achieved 0.66% closed top-1 versus 0.56% over 19 complete label shuffles. At 5% inner pseudo-unknown calibration, observed deliberate unknown acceptance reached 7.39%. Known coverage was 5.30%, with one correct top choice and two correct sets. The equally weighted mouse averages were 0.30% closed top-1 and 7.09% unknown acceptance. The two safety observations were rejected in all three panel configurations by all four methods. They represent only two distinct measurements. Real independent matched negatives remain necessary to assess false-positive control. Neither calibration nor the tiny number of correct assignments supports deployment.

In [complete/observed.csv](complete/observed.csv), coverage on role unknown is the false-acceptance fraction for held targets. Role absent records naturally unrepresented targets and role safety records the separate safety checks. The 1.0 cutoff setting means unrestricted acceptance. See mouse_macro.csv for equal-mouse summaries, ranks.csv and predictions.csv for complete candidate order and decisions, calibration.csv and thresholds.csv for the inner procedure, controls.csv and shuffle_labels.csv for the refitted permutation diagnostics, audit.json and verification.json for reproducibility. The 19 shuffles give a descriptive comparison only.
