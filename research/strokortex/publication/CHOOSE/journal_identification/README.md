# Strokortex | Identifying a perturbation from a measured RNA response

This post hoc CHOOSE analysis asks which training label matches a blinded, measured group response in a different batch. The upstream cell grouping requires guide labels. Each query is the average response of one target in one pool and one cell type. The candidate list uses training data only. A single embryonic stem-cell line, H9, contributed to both batches. Results address transfer across organoid pools and batches. All estimates use already verified source files.

## What is being predicted?

The **forward error** is the MSE between an observed response and the prediction for its correct label. The **identification score** ranks training templates with a single measured query held fixed. Earlier descriptive calculations ranked measured responses with a prediction held fixed, reversing this direction. Query-to-template identification should use the tables here. Shared predictions assign identical templates to every label, giving exactly 50% pairwise accuracy and 1/K top-one credit under tie splitting, with K the size of that cell type's training panel.

### Forecast accuracy and label identification with matched non-targeting controls

| Held batch | Eligible queries / measured | Distinct true labels | Templates per class | Shared versus direct MSE reduction in eligible queries | Direct pairwise | Zero-query pairwise | Direct top-one | Shared top-one |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 52 / 115 | 11 | 8–12 | 20.53% | 64.19% | 62.34% | 31.97% | 10.65% |
| 1 | 69 / 397 | 10 | 6–16 | 17.26% | 63.19% | 59.55% | 17.20% | 11.86% |

Across **all** measured queries, the shared versus direct MSE reductions were 7.24% and 2.97%. Relative to zero change, the shared model increased MSE by 6.43% and 3.61%. These full-support values differ from the restricted retrieval population in the table. With the full panel of 36 labels and zero fallback, direct top-one accuracy was 2.23% and 2.33%, against 2.78% for the fully tied shared templates.

The supported analysis requires at least two training pools for each candidate in the cell type, including the query's true label. The first direction has 9 eligible strata in 3 pools. The reverse has 15 eligible strata in 6 pools. Every eligible label remains a candidate even when it is absent from a held pool. Within a query each competing template farther from the observed response than the true template contributes one point, with half credit for ties within 10^-12. Divide by the number of alternatives. Split top-one credit equally among templates tied at minimum MSE. Aggregate queries equally per type, then types per pool, then pools per held batch. Average the 16 paired draws. The matched references, normalization, query sampling and gene exclusions are shared with the original analysis.

### Interpretation of the controls

The primary identity shuffle reused one assignment across draws, pools and cell types and matched templates by their cross-class eligibility pattern. Of 19,999 randomizations, 80 matched or exceeded the observed direct pairwise score for held batch 2. The mean was 57.11%, with Holm-adjusted P = 0.0324 across eight retrieval comparisons. The reverse adjusted P was 0.4646. The direct top-one adjusted P values were 0.1995 and 0.4827. This randomization assumes conditional exchangeability of labels with the same eligibility profile.

The two most strongly supported targets in batch 2 retrieval, KMT2C and LEO1, account for all correct direct top-one predictions. Both had five training pools in each of the three eligible cell classes. Removing both targets from the query group after inspecting the results, retaining their templates, left 36 queries with 46.95% pairwise accuracy and zero direct top-one accuracy. Ranking templates against an all-zero query gave 18.99% and 9.86% top-one accuracy before these omissions. Thus a model using only template magnitude and the cell type captures substantial apparent retrieval. Exact matching on the vector of training-pool counts permitted just two assignments in the primary direction, with one-sided exact P = 0.50 and Holm-adjusted P = 1. The reverse direction permitted 96 assignments and yielded an adjusted P of 0.667 for direct pairwise ranking. The available evidence supports highly concentrated retrieval and a role for template support. Tumour, mouse and patient generalization are outside this experiment.

### Analysis files

- [Protocol](protocol.md) and [secondary diagnostic plan](sensitivity.md) distinguish the post hoc primary analysis from the additional sensitivity checks.
- The main tables are summary.csv, pools.csv, query.csv and randomization.csv in the results directory. Use level class, reference NTC_depth, subset supported and method same_target for the direct identification score. Use full_36 and the shared_vs_same_pct column to obtain the all-query forward contrast.
- The diagnostic directory contains the control scores, exact-count permutations, target contributions and group definitions. The no-query control uses the zero vector in place of the observed RNA. Centred cosine was explored separately and was not used to select a primary estimator.
- Fractional accuracies in CSV files range from zero to one. Quantities with the suffix _pct are percentage values. Draw ranges and leave-one-pool ranges describe repeated sampling and composition sensitivity.
- The independent check recovered the 48 key identification and MSE summaries to within 2.23 × 10⁻¹⁶. The diagonal comparison matched all 82,272 archived forward scores to within 1.03 × 10⁻¹⁶.

## Portable replay package

Unpack Strokortex_CHOOSE_identification.zip in a fresh folder. The expected subfolder holds reference tables. From the root of the unpacked package, run the command below with a previously unused destination outside the package. The compressed files contain distances and aggregate measurements, with no raw expression matrix.

```sh
python -I -B journal_identification/reproduce.py ../identification_replay
```

For a complete count-based rerun, download CHOOSE_full_dataset_srt.rds and metadata.tsv from [Li et al., Zenodo 8074791](https://doi.org/10.5281/zenodo.8074791) and place both files in a fresh folder. Refer to the [source paper](https://doi.org/10.1038/s41586-023-06473-y) and [E-MTAB-13148](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13148). Use Linux or WSL to run the following command. The script writes one RNA subdirectory in the source folder.

```sh
python -I -B journal_identification/reproduce.py ../identification_rebuilt --source /path/to/public/files
```

Scoring was run with Python 3.13.7, NumPy 2.5.5 and pandas 2.3.3. Count analysis used R 4.6.0, Matrix 1.7-5, SeuratObject 5.4.0 and jsonlite 2.0.0 in Ubuntu 22.04.5 with C.UTF-8 collation. The count path checks the source MD5 and matrix hashes, reproduces the archived sample sets and verifies the previously recorded forward errors. The bundled distance path independently recomputes ranking, conditional permutation tests and all support diagnostics.
