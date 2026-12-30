# Cross-library sensitivity in GSE328363

The public [study](https://www.nature.com/articles/s41586-026-10679-1) profiled developing mouse brain from multiple genetic models. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE328363) provides three cortical or forebrain RNA objects, a multiplex feature index and the study workbook. The sample table and assay metadata agree on the stage-specific identifiers, genotype, sex, library and tags used here. We used all 69 P4 cortical samples in the object and the workbook. The reported P4 Kmt5b count differs from this ledger, so the release retains the object-specific count. P4 and P14 dissections can include hippocampus. We retain the full tissue in the primary analysis and use the authors' available annotation classes separately.

## What the results measure

Predictions are shared across genetic targets. The outer fold withholds the entire test library and removes its query genotype from other training libraries. The outcome measures each mutant against other mutant genotypes (A), all wild-type animals (B), or same-sex wild-type animals (C) within its own library. Reported gains are reductions in MSE relative to zero within each definition. A more positive value means a smaller relative error. Each multiplex contributes equally. Controls shared by several mutants induce dependence.

| Stage | Nuclei | Mapped samples | Scored mutants | Libraries | Genotypes | A | B | C | C minus A, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P14, primary | 59,974 | 74 | 12 | 5 | 9 | −14.28% | −25.47% | −23.09% | −8.81 |
| P4 | 56,260 | 69 | 12 | 3 | 6 | 0.00% | −9.25% | −6.38% | −6.38 |
| E14.5 | 66,969 | 72 | 11 | 3 | 5 | −6.00% | +11.57% | +13.38% | +19.38 |

At P14 the primary change remains negative with any one scoring library removed (−13.24 to −2.54 points). The C-minus-B contrast is +2.39 points. In the P4 balanced panel A cancels algebraically, and omitting one library can reverse the C-minus-A contrast. E14.5 shows a positive whole-tissue contrast across the three omissions (+9.93 to +27.09 points), with different patterns by population. Age, tissue composition, sampled genotypes and library structure vary together. These age-specific results describe transfer across experimental definitions. The direction observed in the development screen varies here. WT animals, the other-mutant reference and within-animal guide controls answer different questions.

For each age inspect scores.csv and changes.csv (omit=ALL for the complete set), losses.csv for units, by_library.csv, support.csv, identity.json, seal.json, audit.json and direct_replay.json. The unit-level estimator includes the full measured axis after removing the eleven target genes, leaving 32,274 genes. A second calculation checks every training template against direct means computed from sample counts. Holding predictions fixed, omit-one-library ranges describe composition sensitivity. No population confidence interval is implied.

## Reproduce

Use a fresh working copy of this directory and its sibling screen directory. Keep the pinned metadata files returned by get_metadata.py in the parent directory. The workflow accepts Python 3.13, NumPy, requests and psutil. R 4.6.0 with Matrix 1.7-5 and SeuratObject 5.4.0 was tested on Ubuntu 22.04 under WSL. Use a writable source cache with at least 6 GB free. Windows launches R in the Ubuntu-22.04 distribution. Native Linux can invoke the same R scripts directly.

```sh
python -I -B ../get_metadata.py
python -I -B fast.py /path/to/cache
python -I -B run.py /path/to/cache analyze
python -I -B check.py
```

On Windows give the cache as a standard drive path without spaces. The three compressed RDS objects are retrieved as binary ranges. The assembly is checked by length and gzip CRC. Compare the measured SHA256 values with source_hashes.json. The local protocol was fixed before RNA parsing, after public design and file headers were inspected. Review the retained row mappings and per-class eligibility before interpreting scores. The analysis imports the deposited RNA counts and metadata. Scripts never read the historical external test.
