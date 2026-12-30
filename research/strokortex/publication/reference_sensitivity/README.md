# Strokortex | Reference selection and response recognition

This module tests how reference populations affect RNA forecasting and how much information remains for identifying a perturbation from measured RNA. All experiments use their own genes, controls and study units. The analyses are descriptive. The historical 12 decisions and their 1% criterion remain separate.

## Start here

Use a clean checkout and Python 3.13.7. The first two checks read packaged results offline. The remaining steps download public metadata and rebuild the small KLF experiment. Run analyses in a disposable copy because some workflows write new receipts. Raw expression matrices stay outside version control.

```sh
python -I -B verify_bundle.py
python -m pip install -r requirements.txt
python -I -B cortex/verify.py --out cortex/run
python -I -B get_metadata.py
python -I -B screen/klf/run.py
python -I -B screen/klf/retrieval/run.py run screen/klf/retrieval/replay
python -I -B screen/klf/retrieval/verify.py screen/klf/retrieval/replay
```

The local lock files document analysis choices and input versions. They carry no public preregistration claim. Checksums apply to the unmodified snapshot. See the linked instructions for fresh raw-data runs.

| Module | Unit and question | Reproduction |
| --- | --- | --- |
| [GSE334303](cortex/README.md) | Held batch and related-library groups. How do four ways of selecting reference cells affect a shared forecast? | Public raw counts to 135 contrasts, 303 matched units, 246 fixed-panel units, complete training-by-scoring reference comparisons and audits. |
| [GSE328363](mouse/README.md) | Mouse models with a held multiplex and genotype. Are the reference effects similar in a different experiment? | Public RNA objects, sample metadata, cell-to-mouse crosswalk, pseudobulk counts, sealed predictions, absolute losses and replay. R and Python. |
| [GSE343291](screen/klf/README.md) | Mouse cortical neurons sorted for bulk RNA. Which changes transfer to other samples? | All sample assignments, batch sensitivities, two reporter panels and their original control arms. |
| [KLF retrieval](screen/klf/retrieval/README.md) | Can a measured change recover one of two or three labels? How often are independent Scramble samples accepted? | Distinct training and evaluation negatives, held labels, full candidate lists and a post hoc batch-conditioned permutation check. |
| [Forward discrimination](forward/README.md) | Can a prediction identify its measured target response in a held-out cortical batch? | Pairwise distance ranks, strict top-1, target-level support, and a Gram identity check. |
| [Historical retrieval](recognition/README.md) | A larger dictionary with seven held mice in turn. | Pinned development pseudobulk inputs required. Summary tables and verification receipts included. Individual query records, rankings and expression arrays remain with the input holder. |

## Interpretation

In the development data the controlled comparison retains the same positive cells, reference count and target panels. The change in pooled gain from random to joint matching was −57.49 percentage points. Both absolute losses fell. Zero-prediction error fell further. The original historical panels and the new balanced draws have different memberships.

The independent genetic-model experiment examines a different contrast. Column C in [the crossed analysis](mouse/reference_cross.csv) means a same-sex WT reference. With the P14 training template fixed to A, moving the scoring reference from A to C changes the gain from −14.28% to −6.28%. Changing the training reference as well yields −23.09%. These secondary calculations, made after the primary scores were inspected, isolate which side of the evaluation changed. They describe different response definitions. The primary comparison changes direction in embryonic forebrain. Under a balanced closed set of other-mutant contrasts the shared template can cancel algebraically, as seen at P4.

The small KLF dictionaries and the larger mouse atlas have different candidate counts and inputs. A high ranking score in a small panel does not establish reliable rejection. Each KLF panel has only four distinct Scramble samples. Unknown treatments and genuine negative controls are separate evaluation groups.

[Systema](https://doi.org/10.1038/s41587-025-02777-8) motivates the distinction between shared variation and perturbation-specific discrimination. Here the primary intervention in the evaluation is the choice of the cells or animals defining the measured contrast. No new clinical or stroke response inference is made.
