# Strokeortex research: cross-condition target response profiles

This directory contains a self-contained, exploratory analysis of published glioblastoma perturbation data. The surrounding repository was originally created for reproducible metadata utilities for the StrokeTime mouse ischaemic brain atlas. This study is a separate research module.

The source study implanted mouse GL261 tumour cells into the brain after the cells had been transduced with a pooled guide library. The authors reported the pre-infected in-vivo experiments in biological triplicate tumours. The published differential-expression tables aggregate the experimental data. This module does not recover individual-animal responses and does not establish animal-level generalisation.

The two comparison conditions are radiotherapy (RT) and no radiotherapy (noRT). Each author-provided log2 fold-change profile compares a target with non-targeting guides in the same treatment condition. The tissue context, treatment and transplanted cell line differ from the neuronal and stroke settings. The analysis describes target-profile alignment and retrieval. It is not a prospective perturbation-prediction benchmark, an independent neuronal replication, or evidence of stroke intervention response.

## Results at a glance

| Profile | Mean cosine for matching targets | Mean cosine under label permutations | Matching target ranked first | Permuted-label mean |
| --- | ---: | ---: | ---: | ---: |
| Full | 0.31854 | 0.15028 | 7 of 33 | 0.996 of 33 |
| Target-centred | 0.36309 | 0.01424 | 5 of 33 | 0.989 of 33 |

![Exploratory full and target-centred alignment and retrieval](output/Figure_S7.svg)

The grey ranges are the 2.5th–97.5th percentiles across 10,000 target-label permutations. They describe the permutation distribution, not confidence intervals for new animals or experiments. The centred mean cosine and top-1 count have unadjusted, one-sided, plus-one permutation probabilities of 0.00009999 and 0.00169983, respectively. Four related exploratory metrics were examined and these values are not adjusted for multiple comparisons. Their interpretation depends on exchangeability of target labels.

For centring, each condition uses the mean of all 33 target profiles, including the query profiles. The 15,146-gene axis is the intersection of finite values across all 66 input tables, with all 42 target symbols in the source filename catalogue excluded. Both operations use information from the evaluation collection. This is a transductive descriptive comparison with known identities, rather than prospective prediction for an unseen target.

## Design and provenance

The source is Liu SJ, Zou C, Pak J, et al. *In vivo perturb-seq of cancer and microenvironment cells dissects oncologic drivers and radiotherapy responses in glioblastoma*. Genome Biology 2024;25:256. [doi:10.1186/s13059-024-03404-6](https://doi.org/10.1186/s13059-024-03404-6).

The author-supplied [differential-expression files](https://github.com/GilbertLabUCSF/gbm_perturb/tree/f831c5e7e995cc59d3710c0321a4ae8732082d80/shared_data/deseq_output) are pinned to commit f831c5e7e995cc59d3710c0321a4ae8732082d80. The author project is licensed under Apache 2.0, reproduced in UPSTREAM_LICENSE.txt. Raw sequencing data are deposited under [PRJNA1005229](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1005229/).

On 30 December 2026, the analysis rules and target pairs were saved before the effect values were read. The 33 paired targets were identified from filenames for which both RT and noRT author tables existed. The source study and its results were already public, and filename availability reflects the authors' previous analysis. The plan is therefore a locally frozen exploratory analysis, not a prospectively registered or blinded independent validation.

The fixed plan and hash are in frozen_protocol.json and frozen_protocol.sha256. The first data row in each source was checked against its filename, and the recorded group pairs and Git blob hashes are in group_validation.json. Each reduced input stores the full feature axis and logFC values from its author table. No genes were selected by P value or effect magnitude. The author tables do not expose per-tumour controls or their exact aggregate weights.

## Reproduce the analysis

The scripts use Python 3.13, NumPy, SciPy, Matplotlib and Requests. One tested environment had Python 3.13.7, NumPy 2.5.5, SciPy 1.16.3, Matplotlib 3.10.7 and Requests 2.32.5.

```bash
python -m pip install -r requirements.txt
python fetch_upstream.py
python analyse.py
python verify.py
python plot.py
```

The first command downloads 66 author tables from the pinned commit, verifies each Git blob SHA, checks every row's target and reference condition, and compares the extracted TSV SHA-256 with the frozen analysis record. It only saves gene symbols and logFC. Run `python fetch_upstream.py --target Abtb1` for a two-file connectivity check.

If direct access to raw GitHub is unreliable, use a local checkout of the source repository at the pinned commit and provide its root to the same checker.

```bash
git clone https://github.com/GilbertLabUCSF/gbm_perturb.git
git -C gbm_perturb checkout f831c5e7e995cc59d3710c0321a4ae8732082d80
python fetch_upstream.py --source-dir gbm_perturb
```

Existing local input files must match the recorded SHA-256. The acquisition script refuses to replace a mismatched file. Re-running the analysis updates output files in this directory. The 10,000 target-label assignments and score rows are regenerated locally.

## Files

- output/summary.json records all four observed metrics, permutation distributions, input hashes and the original timing.
- output/target_scores.csv and the two cosine matrices contain individual target results.
- output/Figure_S7_panel_data.csv provides all plotted values.
- output/genes.txt identifies the common finite axis.
- output/independent_check.json records an independent SciPy cosine-distance reconstruction. The maximum observed difference was below 8 × 10⁻¹⁵.
- analyse.py, verify.py and plot.py regenerate the summaries, independent check and figure from the reduced inputs.

The original analysis and its local archive remain separate. Please cite the source publication and upstream repository when reusing their data.
