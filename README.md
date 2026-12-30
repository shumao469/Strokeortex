# Strokeortex

**Reproducible metadata tools for the StrokeTime mouse ischaemic brain atlas**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Data](https://img.shields.io/badge/GEO-GSE337349-087E8B)

Strokeortex provides a lightweight command-line workflow for downloading the public StrokeTime metadata, summarising study and sample labels, cell classes and post-stroke time points, and preparing a traceable sample inventory for subsequent analyses. This independently maintained repository uses the published **StrokeTime** atlas. The original study's analysis code and full expression matrix are linked below.

[中文说明](README.zh-CN.md) · [Data notes](docs/data_notes.md) · [Original atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337349)

## Research module

[Strokortex publication analyses](research/strokortex/publication/) provides the CHOOSE organoid, human cortical slice, stimulation and reference sensitivity scripts, with protocols and input guidance.

[Strokortex perturbation analysis](research/strokortex/) presents a separate cross-condition exploration of published brain-implanted GL261 tumour-cell responses. Its aggregate tumour profiles and target-label comparisons have a distinct source from the stroke atlas. Neuronal, stroke and animal-level validation require additional datasets.

## Atlas overview

The following counts were computed from the public GEO metadata.

| Measure | Count |
| --- | ---: |
| Cells | 414,359 |
| Source studies | 21 |
| Study-specific sample labels | 103 |
| Major cell classes | 17 |

Sample labels are counted jointly with study identifiers. Animal-level analyses require the original studies' animal identities, pooling records and control designs. The atlas supports exploration of cell-state distributions over time. Controlled target-intervention questions require suitable perturbation data.

## Quick start

Install Python 3.10 or later, then clone this repository and create an environment.

```bash
git clone https://github.com/shumao469/Strokeortex.git
cd Strokeortex
python -m venv .venv
```

Activate the environment on Windows PowerShell.

```powershell
.\.venv\Scripts\Activate.ps1
```

On macOS or Linux, use the following command.

```bash
source .venv/bin/activate
```

Install the tool and retrieve the public metadata.

```bash
python -m pip install --upgrade pip
python -m pip install -e .
stroketime download --directory data
stroketime summarize --metadata data/GSE337349_StrokeTime_metadata.rds --out results
```

The download also retrieves the metadata dictionary. Existing files are reused. The summarisation prints a summary and produces these files.

| File | Content |
| --- | --- |
| `results/summary.json` | Cell, study, sample-label and class counts with the input SHA-256 |
| `results/sample_cell_counts.csv` | Cell counts by study, sample, model, time and cell class |

A CSV file containing the required columns can also be used with `stroketime summarize --metadata metadata.csv --out results`. The required columns are `Repository.Study.ID`, `Repository.Sample.ID`, `cellclass`, `model`, `time.point` and `time.group`.

The installed command and Python module retain the name `stroketime` so existing scripts continue to run.

## Workflow

1. Obtain the metadata and dictionary from [GEO GSE337349](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337349).
2. Read the RDS data frame, check required fields and count missing values.
3. Summarise cells by study and sample label, preserving model, time and cell-class fields.
4. Record the input SHA-256 to support provenance checks.
5. Use each original study's biological-replicate and control information to design subsequent holdouts.

## Repository layout

```text
Strokeortex/
├── src/stroketime/cli.py     # Download, read and summarise metadata
├── tests/test_cli.py         # Unit tests with synthetic data
├── docs/                     # Data provenance and interpretation
├── examples/                 # Example summaries
├── pyproject.toml            # Package configuration
└── README.md
```

Run the tests from the repository root.

```bash
python -m unittest discover -s tests -v
```

## Data and citation

- [Original StrokeTime article](https://doi.org/10.1016/j.isci.2026.117938)
- [GEO accession and supplementary files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337349)
- [Original study's code](https://github.com/jopeptid/StrokeTime-paper-code-repository)

Please cite the original atlas and its source studies when using the data. GEO provides the full count matrix, approximately 1.8 GB. The default workflow downloads metadata only, allowing sample design to be examined first. Expression analysis can use the complete matrix with suitable R or single-cell tools.

## Further analyses

The sample inventory can support study-level holdouts, time-point holdouts and cell-class stratification. A population-state distribution study can compare persistence, time regression and optimal transport, with biological replication checked against each original study.
