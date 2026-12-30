# Strokortex · cross-donor validation in human cortical slice cultures

This study tests two questions in prenatal human cortical slices. How accurately does a response profile averaged across targets predict a new donor's response, compared with an average for that specific target? Once a grouped response has been measured, how well does it distinguish five candidate labels?

## Primary results

The [source study](https://doi.org/10.1038/s41586-025-09997-7) contributed 18,082 cells with author annotations. The single-target and non-targeting set across four biological classes contained 9,224 cells. The main matched comparison retained 8,163 treated cells and 1,004 distinct controls, forming 69 of 80 possible individual × class × target queries in 14 donor–class strata. All five target templates had at least two training individuals in every stratum. The RNA axis comprises 38,588 genes after masking all five target coordinates. Each donor spans two technical lanes. Three donors were sampled after 14 days in culture, one after 12 days. Day and individual effects overlap.

With matched non-targeting controls, equal-donor MSE was 0.00504706 for zero change, 0.00580901 for a shared prediction and 0.00610447 for the same-target prediction. The shared prediction reduced MSE by **4.84% relative to the same-target prediction**. Three of four donors contributed a reduction. Zero change had the lowest MSE. This comparison concerns a target contrast, whereas the class-average outcome is reported separately in the mu columns.

| Held donor | Queries | Shared vs same-target MSE reduction | Correct first choices | Measured top-one | Zero-query top-one |
|---|---:|---:|---:|---:|---:|
| GW19#199-M | 20 | +7.21% | 12 | 60.0% | 20.0% |
| GW19#240719-F | 20 | +11.97% | 9 | 45.0% | 20.0% |
| GW20#200-F | 9 | −0.62% | 6 | 67.5% | 22.5% |
| GW22#201-F | 20 | +5.10% | 13 | 65.0% | 20.0% |

For grouped measured queries, direct same-target templates attained 59.375% top-one and 79.53125% pairwise accuracy. The shared predictor ties all labels and splits top-one credit to 20%, with 50% pairwise credit. When every measured query was replaced by a zero vector, template norms alone achieved 20.625% top-one and 51.5625% pairwise accuracy. The zero-query diagnostic ranks templates and differs from the zero-change prediction baseline. Overall measured strict hits were 40 of 69 versus 14 of 69 with zero queries. Percentages first average queries within each class, classes within each donor, then donors equally, so raw hit fractions and reported percentages differ.

Target-wise raw hits were 14/14 for ARX, 11/14 for SOX2, 10/14 for ZNF219, 3/14 for NEUROD2 and 2/13 for NR2E1. The primary identity-permutation benchmark used all 120 joint label assignments. Pairwise and fractional top-one each gave P = 1/120, with two-test Holm adjustment to 0.0167. A post hoc exact-support restriction admitted 24 permutations, giving P = 1/24 for each and 0.0833 after the same correction. These conditional benchmarks address label correspondence under their respective exchangeability assumptions. The four donors define biological replication.

## Sensitivities and interpretation

The shared-versus-same-target MSE reduction was 8.38% using other single targets as reference, 6.22% after depth balancing under non-targeting controls, and 9.68% when requiring one matched cell per arm. Removing each individual and rebuilding the remaining folds gave 0.97–6.63% under the primary reference. The day-14 subset gave 0.97%, with 22/49 same-target predictions and 20/49 shared predictions falling back to zero because fewer than two training donors were available. The primary comparison had complete template support. Sensitivity runs use the prespecified zero fallback and report diagnostic full-panel ranks.

This public development replication fits the estimators within one newly selected independent study, holding out a whole donor each time. It evaluates a common method across studies. A direct transfer of fixed model coefficients and a disease-specific prediction each require a separate design. Matching on class and sequencing depth conditions on potentially treatment-dependent quantities. Shared controls induce correlations across targets. The historical twelve-comparison criterion remains separate.

## Reproduce

Use the [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284197) and its public [processed slice file](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284197/suppl/GSE284197_slice.h5ad). Run from an extracted copy with Python 3.13 and the listed dependencies. The example downloads and reads a 475,632,910-byte processed file. The scripts verify its local SHA-256 digest. For a local copy, pass its path as the final argument of each Python command. The programs overwrite result tables in the working directory. The archive supplies reference tables alongside code.

```sh
python -m pip install -r requirements.txt
curl -fL -C - -o GSE284197_slice.h5ad https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284197/suppl/GSE284197_slice.h5ad
python -I -B cortex.py GSE284197_slice.h5ad
python -I -B verify.py GSE284197_slice.h5ad
```

The local protocol and timestamp record the specification before expression scoring. The diagnostic file and timestamp mark later checks. Source labels and support ledgers give cell counts. Query and template loss tables contain the full forward and retrieval comparisons. Summary, donor and class tables use the prespecified hierarchy. Identification and permutation tables specify conditional null calculations. The independent implementation in verify.py rebuilds lane contrasts from group sums and checks all 946 query records and 4,730 template distances, including sensitivities. The diagnostic hits table provides donor and target breakdowns.

Ding JW, Kim CN, Ostrowski MS et al. Dissecting gene regulatory networks governing human cortical cell fate. Nature 651, 732–742 (2026). [doi:10.1038/s41586-025-09997-7](https://doi.org/10.1038/s41586-025-09997-7). Source series GSE284197, accession PRJNA1197574.
