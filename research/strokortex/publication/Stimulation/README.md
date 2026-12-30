# Human donor transfer and stimulus identification

This package reproduces two leave-one-donor-out analyses from group-level dot products. Both human studies were previously used for method development. The analyses here evaluate prediction and condition retrieval in two human stimulation panels. The biological replicate is a donor. Repeated wells and individual cells contribute to constructing a response.

## Files and commands

The score replay uses Python 3.13.7 and NumPy 2.5.5. Install h5py 3.15.1 for the optional H5AD source reconstruction. Run from the extracted directory with a fresh output name.

```sh
python -I -B replay.py run1
```

This command reconstructs the squared-error losses and condition ranks for all donor folds, removes one donor at a time and refits, applies 20,000 paired donor reweightings, and recomputes 1,999 label permutations per cohort. It compares every row and column against the six reference CSV tables in `expected`. The script checks labels exactly and numeric fields to 1e-7. The independent direct-vector audit reproduced all 1,108 query scores within 4e-17 in raw units and checked the first re-randomization from each dataset. See `expected/verification.json`.

Each compressed npz file stores the lower triangle of the matrix of inner products of treatment-minus-reference vectors divided by the gene count, the ordered donor and condition axes, the coordinate count, and control residual norms. Each row is indexed first by donor and then by condition. A fold's templates use the training donors alone. Arithmetic for a held query uses its inner products with training templates. The two scripts keep the original local analysis lock for provenance. The files referenced in the lock include the private execution environment's cache receipts. The public replay requires only this distribution.

To check the compact inputs from their public source files, use matching releases at the listed links. Pass the paths to the program. The commands expect the original full files and check the file hashes. The row manifests identify one fixed draw using zero-based matrix row or column indices. No individual count vectors are included in the package.

```sh
python -I -B rebuild.py GSE186301 /path/to/GSE186301_Counts_ProteinCodingGenes.txt.gz
python -I -B rebuild.py Parse10M /path/to/20260203_Parse_10M_PBMC_cytokines.h5ad
```

## Study design and interpretation

[GSE186301](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186301) includes four human iPSC-derived microglial donor lines, two female and two male. We retain the seven stimulation and time labels, including combination conditions. The donor's controls were sampled at zero hours. Group means use 128 cells. The 128-cell disjoint null subset is balanced by processing pool with the reference subset. Control pairs within a given pool follow sorted SHA-256 order using the key GSE186301-stimulus-time-v1, donor, pool and matrix cell ID. Conditions include stimulation, duration and handling effects. [Original paper](https://doi.org/10.1242/dmm.049349)

[Parse Biosciences, 10 Million Human PBMCs in a Single Experiment](https://www.parsebiosciences.com/datasets/10-million-human-pbmcs-in-a-single-experiment/), distributed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), supplied the 3 February 2026 H5AD release. We selected CD14 monocytes with 400–7,000 detected genes and mitochondrial fraction below 15%, using the release's cell_type field. Deterministic PCG64 sampling drew 100 cells per treatment and PBS well without replacement. The seed is the first eight bytes of SHA-256 over `Parse10M|20261210|<group>`, interpreted as a big-endian integer. Treatment keys use `treat|<donor>|<suffix>` and PBS keys use `pbs|<donor>|<well>`. We used donor-verified sample suffixes. Three suffixes, C3a, IL-18 and TGF-beta1, have different cytokine-field names in the source map. Treat this as a study-label retrieval task. [Oesinghaus et al., A single-cell cytokine dictionary of human peripheral blood](https://doi.org/10.64898/2025.12.12.693897)

The adapted data in this package consist of selected row indices, group-level summaries, response products and calculated statistics. Parse-derived material retains the source's attribution and noncommercial terms. The H5AD source file is approximately 44.4 GB. Rebuilding directly from that file involves substantial disk access. The compact replay is the fast path.

## Comparing responses with identifying a condition

The forward comparison uses the training mean for the specified stimulus versus the mean over all training conditions and the zero forecast. A positive gain means lower MSE. The inverse comparison starts with the held donor's measured RNA contrast and ranks all training-condition means by squared distance. Shared templates tie exactly. The paired rates give a half credit for ties, and Top-1 splits credit across equally nearest candidates. The CSV tables express these rates as fractions per query and percentages in the summaries. These are closed-set condition labels. Genetic target identification, prospective stroke validation and novel-stimulus rejection require their own evidence.

| Donor panel | Shared gain over zero | Same-condition gain over zero | Shared gain over same | Top-1 known stimulus | Tied baseline | Pairwise |
|---|---:|---:|---:|---:|---:|---:|
| Microglia, 4 donors and 7 regimens | 53.17% | 72.89% | −72.78% | 20/28 | 14.29% | 94.05% |
| Blood, 12 donors and 90 stimuli | 1.03% | 28.69% | −38.80% | 585/1,080 | 1.11% | 92.03% |

All four rank tests gave a one-sided Monte Carlo P value of 0.0005 and a Holm-adjusted value of 0.002. Within-donor exchangeability is an assumption. Shared physical positions, time labels or processing effects could contribute to the separation of conditions. Pooled treatment effects and the transfer of condition-specific estimates can coexist. The paired ranges describe composition sensitivity conditional on the observed donors.
