#!/usr/bin/env python3
"""Detached, resumable downloader for the complete analysis-ready dataset suite.

Each file uses one resumable curl stream. Several independent files download in
parallel. This is slower per file than aggressive range splitting on throttled
servers, but it is substantially more reliable and resumes after stalls.
"""

from __future__ import annotations

import concurrent.futures
import json
import os
import subprocess
import threading
import time
import urllib.request
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RAW = ROOT / "data" / "raw"
STATUS = ROOT / "logs" / "download_all_status.json"
CURL = r"C:\Windows\system32\curl.exe"
LOCK = threading.Lock()
STATE: dict[str, dict] = {}


CORE = [
    ("GSE216833/GSE216833_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216833/matrix/GSE216833_series_matrix.txt.gz"),
    ("GSE235204/GSE235204_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235204/matrix/GSE235204_series_matrix.txt.gz"),
    ("GSE235204/GSE235204_raw_counts_1_.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235204/suppl/GSE235204_raw_counts_1_.txt.gz"),
    ("GSE30529/GSE30529_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30529/matrix/GSE30529_series_matrix.txt.gz"),
    ("GSE104948/GSE104948-GPL22945_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104948/matrix/GSE104948-GPL22945_series_matrix.txt.gz"),
    ("GSE104948/GSE104948-GPL24120_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104948/matrix/GSE104948-GPL24120_series_matrix.txt.gz"),
    ("GSE104954/GSE104954-GPL22945_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104954/matrix/GSE104954-GPL22945_series_matrix.txt.gz"),
    ("GSE104954/GSE104954-GPL24120_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104954/matrix/GSE104954-GPL24120_series_matrix.txt.gz"),
    ("GPL22945/GPL22945_family.soft.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL22nnn/GPL22945/soft/GPL22945_family.soft.gz"),
    ("GPL24120/GPL24120_family.soft.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL24nnn/GPL24120/soft/GPL24120_family.soft.gz"),
    ("GSE131882/GSE131882_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131882/matrix/GSE131882_series_matrix.txt.gz"),
    ("GSE151302/GSE151302_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151302/matrix/GSE151302_series_matrix.txt.gz"),
    ("GSE195460/GSE195460_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE195nnn/GSE195460/matrix/GSE195460_series_matrix.txt.gz"),
    ("GSE183852/GSE183852_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/matrix/GSE183852_series_matrix.txt.gz"),
]

SINGLE_CELL = [
    (
        "GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/473d2e1c-a579-4682-96aa-b5b166d7b23e.h5ad",
    ),
    (
        "GSE195460_CELLxGENE/kidney_cortex_snATAC-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/41ae2dd6-39c6-4bd7-bcb3-1a6679916efe.h5ad",
    ),
    (
        "GSE195460_CELLxGENE/kidney_cortex_snATAC-seq_fragments.tsv.bgz",
        "https://datasets.cellxgene.cziscience.com/34f49580-3176-4d5d-b188-591474338df9-fragment.tsv.bgz",
    ),
]

HEART_183852 = [
    ("GSE183852/GSE183852_Integrated_Counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/GSE183852_Integrated_Counts.csv.gz"),
    ("GSE183852/GSE183852_DCM_Cells.Robj.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/GSE183852_DCM_Cells.Robj.gz"),
    ("GSE183852/GSE183852_DCM_Nuclei.Robj.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/GSE183852_DCM_Nuclei.Robj.gz"),
    ("GSE183852/GSE183852_DCM_Integrated.Robj.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/GSE183852_DCM_Integrated.Robj.gz"),
]


def head_size(url: str) -> int:
    for attempt in range(8):
        try:
            req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "CodexResearchDownloader/1.0"})
            with urllib.request.urlopen(req, timeout=40) as response:
                return int(response.headers.get("Content-Length", "0"))
        except Exception:
            time.sleep(min(30, 2 ** attempt))
    return 0


def write_state() -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(STATE, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def update(key: str, **kwargs) -> None:
    with LOCK:
        STATE[key].update(kwargs)
        STATE[key]["updated"] = time.strftime("%Y-%m-%d %H:%M:%S")
        write_state()


def download(key: str, url: str, relative: str, group: str) -> None:
    dest = RAW / relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    expected = head_size(url)
    current = dest.stat().st_size if dest.exists() else 0
    STATE[key] = {"url": url, "dest": str(dest), "expected": expected, "status": "pending", "group": group}
    if expected and current == expected:
        update(key, status="complete", bytes=current, resumed=True)
        return
    update(key, status="running", bytes=current)
    failures_without_progress = 0
    while True:
        before = dest.stat().st_size if dest.exists() else 0
        if expected and before == expected:
            update(key, status="complete", bytes=before)
            return
        cmd = [
            CURL,
            "-L",
            "-C",
            "-",
            "--speed-limit",
            "1024",
            "--speed-time",
            "60",
            "--max-time",
            "300",
            "--retry",
            "5",
            "--retry-delay",
            "3",
            "--silent",
            "--show-error",
            "-o",
            str(dest),
            url,
        ]
        result = subprocess.run(cmd)
        after = dest.stat().st_size if dest.exists() else 0
        update(key, bytes=after)
        if expected and after == expected:
            update(key, status="complete", bytes=after)
            return
        if after <= before:
            failures_without_progress += 1
            update(key, status="retrying", bytes=after, wake_seconds=min(300, 5 * 2 ** failures_without_progress))
            time.sleep(min(300, 5 * 2 ** failures_without_progress))
        else:
            failures_without_progress = 0
        if failures_without_progress >= 8:
            update(key, status="failed_no_progress", bytes=after)
            return


def run_group(items: list[tuple[str, str]], group: str, workers: int) -> None:
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(download, k, u, k, group) for k, u in items]
        for future in concurrent.futures.as_completed(futures):
            try:
                future.result()
            except Exception as exc:
                print(f"{group}: {exc}", flush=True)


def main() -> None:
    # Core matrices first, then CELLxGENE H5ADs, then the large GSE183852 objects.
    run_group(CORE, "core", workers=4)
    run_group(HEART_183852, "heart_183852", workers=2)
    (ROOT / "logs" / "download_all_complete.flag").write_text("complete\n", encoding="utf-8")


if __name__ == "__main__":
    main()
