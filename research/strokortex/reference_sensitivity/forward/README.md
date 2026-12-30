# Forward discrimination across cortical batches

For a forecast associated with a given perturbation, compute the fraction of other measured profiles that are farther away than its matching observation. We use the [pairwise scoring rule of Systema](https://github.com/mlbio-epfl/systema/blob/main/evaluation/centroid_accuracy.py) on response contrasts. See [the protocol](protocol.md) for the changed input, panel, estimand and scope. The other [retrieval experiment](../recognition/README.md) reverses the query direction. It starts with measured RNA.

Run from the module root after the [cortical matrix preparation](../cortex/README.md). The two arguments are the directory containing the twelve prepared NPZ files and a new destination directory.

```sh
python -I -B forward/score.py cortex/replay forward/replay
```

The 303 observations cover 31 batch and marker combinations. The same targets are evaluated for all methods. A training estimate of the target residual is available for 282 units. The other 21 retain a shared-only prediction. Both definitions use the same target panels. Their cell memberships vary. See [the controlled draws](../cortex/README.md) to isolate the reference sampling rule.

| Batch holdout | Forecast | Pairwise discrimination | Weighted top-1 | Raw hits / 303 |
|---|---|---:|---:|---:|
| Broad | Shared | 50.00% | 13.58% | 31 |
| Broad | Shared + residual | 49.91% | 13.00% | 28 |
| Joint | Shared | 50.00% | 13.58% | 31 |
| Joint | Shared + residual | 49.89% | 14.11% | 33 |

A shared vector ranks all targets identically. Its pairwise score averages exactly one half by construction because each distinct-distance pair contributes one win. A shared vector also yields one nearest match per panel. Under joint matching the residual model's group deletion range is 49.66% to 50.06%, a sensitivity check conditional on the fitted predictions. These scores pertain to repeated targets and held technical groups. Interpretation is limited to this development experiment.

[Target results](complete/target.csv) include every query, alternative count, number of pairwise wins, strict top-1 decision, closest label, squared loss and training support. [Aggregates](complete/summary.csv) give all twelve method and holdout combinations. A separate Gram identity verifies the ordering of every alternative distance. File hashes, calculation time and residual discrepancy are recorded alongside the results.
