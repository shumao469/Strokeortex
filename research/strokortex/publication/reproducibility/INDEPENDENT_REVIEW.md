# Independent computational replay

Execution used a newly constructed copy of the frozen development package. The original SHA-256 manifest listed 358 files, and all files matched. The one-command runner was tested with the optional public processed cortical-slice H5AD input. The six stages completed with exit code 0.

| Stage | Execution | Verified outcome |
| --- | --- | --- |
| Summary | Recompute aggregate comparisons and check all 358 source hashes | Passed |
| Historical | Recalculate from stored development loss tables | 0/12 historical 1% decisions passed |
| CHOOSE | Recompute scores from archived distance and aggregate arrays | All expected score and diagnostic tables matched |
| Human stimulation | Recompute group-product forecasts, ranks, permutations and sensitivity results | Six archived reference tables matched |
| Cortical slices | Refit leave-one-donor-out analyses from GSE284197 processed H5AD | 69 primary contrasts, four donors, shared vs same-target reduction 4.8401% |
| Cortical independent verifier | Reconstruct contrasts and independently recompute query and template scores from the H5AD | 946 query records and 4,730 template distances checked, maximum absolute discrepancy 5.55e-16 |

The paired absolute mean-squared errors for the primary cortical slices are 0.00504706 (zero), 0.00580901 (shared) and 0.00610447 (same target). For CHOOSE, shared versus same-target reductions are 7.2399% and 2.9721% across the two H9-derived batch directions. The two human stimulation cohorts are development datasets. The slice-source SHA-256 is fc1871b4e8ef6cf501f01289569fcb5eb27a7b5127faa68c863db9349049aaa8.

This is a new execution of the existing analysis and verifier code in a fresh working directory, using the same frozen data and design. It does not establish an independent biological replication beyond the studies already reported, and the CHOOSE and stimulation steps replay cached products rather than recomputing raw assay matrices. Reserved external outcomes were not accessed.

The archive is `Strokortex_reproduction_bundle.zip`, SHA-256 a36a9bcbbd534244fef7e214ce0761694028f927c342787b281eb5b853f73ad3, containing 361 files and 21,905,079 bytes. It includes no full expression matrix. Source data and derived data retain original licence terms. Parse data are CC BY-NC 4.0 and the source and changes are identified in the archive README. CHOOSE Zenodo record 8074791 reports CC BY 4.0. Other components require source-specific licence review before redistribution.

The companion reproducibility bundle provides the expected tables, distance caches and `SHA256.txt` required for score replay. The frozen source README uses historical figure numbering; the bundle README gives the revised S2–S10 to S1–S9 mapping. Source-specific data reuse and human-data conditions require verification. A DOI archive has not yet been assigned.

## Publication scan

All text files and three gzip-compressed tables were scanned for common credential patterns, direct user-directory paths and email addresses. No confirmed credential, direct personal identifier or user-directory path was found. Three legacy scripts contain local H:/Dataset paths. This scan does not establish the absence of secrets or identifiable information.

The slice tables include source-study pseudonymous donor labels, a gestational-week and sex-style code, and donor-linked group results. Other tables contain public-source line IDs, donor codes and selected matrix row numbers. The NPZ files contain group-level inner products, donor codes and condition labels. The two BIN files contain compact computed distances, rather than the full expression matrix. No direct names, personal contacts or complete assay matrices were found by this examination. Because source IDs may be linkable and the human cohort is small, the scan cannot establish zero re-identification risk. Relevant source study terms and ethics should be reviewed before release.

The GEO series records for GSE186301, GSE284197, GSE328363, GSE334303 and GSE343291 are marked public, but no explicit redistribution licence was found in their GEO text records. Public availability alone does not establish permission for every derived file. Parse Biosciences explicitly offers its source data under CC BY-NC 4.0 and separate commercial licensing. The Zenodo API for CHOOSE record 8074791 identifies CC BY 4.0. No blanket non-commercial redistribution prohibition was identified, but the terms of the other sources have not been conclusively established.

