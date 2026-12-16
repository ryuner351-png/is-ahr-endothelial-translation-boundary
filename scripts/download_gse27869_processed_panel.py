#!/usr/bin/env python3
"""Download the 400 GSE27869 processed sample tables from the BioStudies mirror."""

from __future__ import annotations

import concurrent.futures
import json
import subprocess
import time
from pathlib import Path

import pandas as pd


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RAW = PROJECT / "data/raw/GSE27869"
OUT = RAW / "processed_files"
BASE_JSON = RAW / "biostudies_E-GEOD-27871.json"
SAMPLE_MAP = RAW / "GSE27869_sample_map.csv"
SUBSET_MAP = RAW / "GSE27869_validation_subset_map.csv"
URL_ROOT = "https://ftp.ebi.ac.uk/biostudies/fire/E-GEOD-/871/E-GEOD-27871/Files/"


def find_processed_files(obj, found):
    if isinstance(obj, dict):
        if str(obj.get("type", "")).lower() == "processed data":
            def flatten(x):
                if isinstance(x, dict):
                    if "path" in x:
                        found.append(x)
                    else:
                        for v in x.values():
                            flatten(v)
                elif isinstance(x, list):
                    for v in x:
                        flatten(v)
            flatten(obj.get("files", []))
        else:
            for v in obj.values():
                find_processed_files(v, found)
    elif isinstance(obj, list):
        for v in obj:
            find_processed_files(v, found)


def download(row):
    path = OUT / row["file"]
    expected = int(row["expected_bytes"])
    url = URL_ROOT + row["file"]
    while True:
        size = path.stat().st_size if path.exists() else 0
        if size == expected:
            return row["file"], size
        if size > expected:
            path.unlink()
            size = 0
        subprocess.run(
            [
                "curl.exe", "-L", "--fail", "--silent", "--show-error",
                "--connect-timeout", "30", "--max-time", "300",
                "--retry", "5", "--retry-all-errors", "--retry-delay", "2",
                "-C", "-", "-o", str(path), url,
            ]
        )
        after = path.stat().st_size if path.exists() else 0
        if after > size:
            print(f"PROGRESS {row['title']} {after}/{expected}", flush=True)
        if after == expected:
            return row["file"], after
        time.sleep(2)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    obj = json.loads(BASE_JSON.read_text(encoding="utf-8"))
    found = []
    find_processed_files(obj, found)
    files = pd.DataFrame(
        [
            {"gsm": x["path"].split("_", 1)[0], "file": x["path"], "expected_bytes": x["size"]}
            for x in found
            if x["path"].startswith("GSM") and x["path"].endswith("_sample_table.txt")
        ]
    )
    targets = pd.read_csv(SUBSET_MAP)
    records = targets[["gsm", "title", "file", "expected_bytes"]].to_dict(orient="records")
    complete = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(download, r) for r in records]
        for f in concurrent.futures.as_completed(futures):
            f.result()
            complete += 1
            print(f"COMPLETE_COUNT {complete}/{len(records)}", flush=True)
    print("PANEL_DOWNLOAD_COMPLETE", len(records))


if __name__ == "__main__":
    main()
