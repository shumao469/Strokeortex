"""Summarize public StrokeTime cell metadata without loading expression counts."""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

import pandas as pd

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE337nnn/GSE337349/suppl/"
FILES = ("GSE337349_StrokeTime_metadata.rds", "GSE337349_StrokeTime_data_dictionary.csv.gz")
METADATA_SHA256 = "9d0900a60e99b10315144414c8d69aee61c7a1a397551c1e0f5f3469979a4f36"
REQUIRED = ["Repository.Study.ID", "Repository.Sample.ID", "cellclass", "model", "time.point", "time.group"]


def download(directory: Path):
    directory.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        dest = directory / name
        if dest.exists():
            if name == FILES[0] and sha256(dest) != METADATA_SHA256:
                raise ValueError(f"Existing metadata checksum differs from the verified release: {dest}")
            print(f"Using existing {dest}", flush=True)
            continue
        partial = directory / (name + ".part")
        print(f"Downloading {name}", flush=True)
        urllib.request.urlretrieve(BASE + name, partial)
        if name == FILES[0] and sha256(partial) != METADATA_SHA256:
            raise ValueError(f"Downloaded metadata checksum differs from the verified release: {partial}")
        partial.replace(dest)


def read_metadata(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".rds":
        import pyreadr
        objects = pyreadr.read_r(str(path))
        if len(objects) != 1:
            raise ValueError("Expected one data frame in RDS")
        frame = next(iter(objects.values()))
    else:
        frame = pd.read_csv(path)
    missing = sorted(set(REQUIRED) - set(frame.columns))
    if missing:
        raise ValueError(f"Missing metadata columns: {missing}")
    return frame


def summarize(frame: pd.DataFrame, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    # Sample identifiers are study-scoped labels, not verified animal IDs.
    cols = ["Repository.Study.ID", "Repository.Sample.ID", "model", "time.point", "time.group", "cellclass"]
    counts = frame.groupby(cols, dropna=False, observed=True).size().rename("cells").reset_index()
    counts.to_csv(out / "sample_cell_counts.csv", index=False)
    summary = {
        "cells": len(frame),
        "studies": int(frame["Repository.Study.ID"].nunique()),
        "study_sample_labels": int(frame[["Repository.Study.ID", "Repository.Sample.ID"]].dropna().drop_duplicates().shape[0]),
        "cell_classes": int(frame["cellclass"].nunique()),
        "missing_required": {c: int(frame[c].isna().sum()) for c in REQUIRED},
        "unit_note": "Sample labels require original-study animal and pooling verification for biological inference.",
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def sha256(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    fetch = sub.add_parser("download", help="Fetch public metadata and data dictionary")
    fetch.add_argument("--directory", type=Path, default=Path("data"))
    audit = sub.add_parser("summarize", help="Write sample-level metadata summaries")
    audit.add_argument("--metadata", type=Path, required=True)
    audit.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    if args.command == "download":
        download(args.directory)
    else:
        frame = read_metadata(args.metadata)
        result = summarize(frame, args.out)
        result["input_sha256"] = sha256(args.metadata)
        (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
