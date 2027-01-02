# Strokortex publication analyses

This directory contains the analysis scripts and protocols used for shared-response forecasting, reference sensitivity and intervention identification. The analyses cover CHOOSE brain organoids, donor-held human cortical slices, human stimulation datasets and the mouse cortical screen. Each directory retains its analysis protocol and historical script names.

## Contents

- `CHOOSE/` contains organoid response and target identification analyses.
- `Slices/` contains cortical slice processing and verification scripts.
- `Stimulation/` contains donor-held stimulation analysis and replay scripts.
- `reference_sensitivity/` contains mouse and cortical comparison, retrieval and scoring workflows.
- `Historical/` and `KLF/` contain historical result verification scripts and protocols.
- `figure_workflow/` records the earlier figure reconstruction scripts and plotted values, with the environment and later author edits described separately.

## Inputs and execution

The [reproducibility bundle](reproducibility/) contains scripts, compact cached distances, expected score tables and a one-command replay. Its README describes the tested stages, input checksums and source-specific data terms. Full expression matrices and reserved external outcomes are not included. Replay and verification commands in the component READMEs require the corresponding inputs in their recorded directory structure. Consult the data providers and the reproducibility bundle for access conditions. The public processed human cortical slice data are GSE284197. Pass the input file explicitly to `Slices/cortex.py` and `Slices/verify.py`.

`CHOOSE/journal_identification/reproduce.py` provides the score-replay entry point when its recorded cached inputs are available. The historical `run.py` wrapper records a Windows and WSL environment and a machine-specific path. Adapt it to the execution environment. The protocol documents preserve the original analysis sequence and data definitions.

The paper uses supplementary figure numbers S1–S9. Historical source files may retain earlier S2–S10 labels, which map in order to the new S1–S9. The original 12 comparisons and 1% criterion refer to the historical atlas benchmark. The additional analyses address separately defined comparisons. Reserved external outcomes are outside this code release.

The [figure verification report](FIGURE_VERIFICATION.md) records numerical checks and caption recommendations for the author-edited figures.

## Data and licences

Source datasets have their own access and reuse terms. Parse Biosciences data and derived materials are subject to the provider's non-commercial attribution terms (CC BY-NC 4.0 where applicable). The repository's code licence does not replace dataset licences. Obtain source data directly from their providers and check the current terms.
