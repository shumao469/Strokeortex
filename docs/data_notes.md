# Data notes

The input is the StrokeTime metadata from GEO accession GSE337349. In the data dictionary, `orig.ident` is a sample label, and `Repository.Study.ID` together with `Repository.Sample.ID` identifies the source. The `model` field records stroke models and some control categories. `time.point` and `time.group` describe sampling time.

The atlas integrates several studies. Cell counts reflect sampling, tissue processing and sequencing design. Animal-level analysis requires verification of the relationship between samples and animals in the original studies. For cross-study evaluation, define the study splits, control groups, time conventions and evaluation metrics before analysing outcomes. The original study maintains the full expression matrix and analysis workflow.

The example summaries use `GSE337349_StrokeTime_metadata.rds`, with SHA-256 `9d0900a60e99b10315144414c8d69aee61c7a1a397551c1e0f5f3469979a4f36`.
