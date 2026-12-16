#!/usr/bin/env python3
"""Resumable, multi-threaded downloader for the study's public data."""

from __future__ import annotations

import concurrent.futures
import json
import math
import os
import re
import subprocess
import sys
import threading
import time
import urllib.request
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RAW = ROOT / "data" / "raw"
PARTS = ROOT / "data" / "download_parts"
STATUS = ROOT / "logs" / "download_status.json"
CURL = r"C:\Windows\system32\curl.exe"
LOCK = threading.Lock()
STATE: dict[str, dict] = {}


SMALL_DIRECT = [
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

DIRECTORY_H5 = []

LARGE_DIRECT = [
    (
        "GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/473d2e1c-a579-4682-96aa-b5b166d7b23e.h5ad",
    ),
    (
        "GSE195460_CELLxGENE/kidney_cortex_snATAC-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/41ae2dd6-39c6-4bd7-bcb3-1a6679916efe.h5ad",
    ),
    ("GSE183852/GSE183852_Integrated_Counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/GSE183852_Integrated_Counts.csv.gz"),
    ("GSE183852/GSE183852_DCM_Cells.Robj.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/GSE183852_DCM_Cells.Robj.gz"),
]


def write_state() -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(json.dumps(STATE, indent=2, ensure_ascii=False), encoding="utf-8")


def head_size(url: str) -> int:
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "CodexResearchDownloader/1.0"})
            with urllib.request.urlopen(req, timeout=30) as response:
                return int(response.headers.get("Content-Length", "0"))
        except Exception:
            time.sleep(2 * (attempt + 1))
    return 0


def update(key: str, **kwargs) -> None:
    with LOCK:
        STATE[key].update(kwargs)
        STATE[key]["updated_epoch"] = time.time()
        write_state()


def curl(url: str, dest: Path, extra: list[str] | None = None) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        CURL,
        "-L",
        "--retry",
        "10",
        "--retry-delay",
        "2",
        "--speed-limit",
        "1024",
        "--speed-time",
        "60",
        "--silent",
        "--show-error",
    ]
    if extra:
        cmd.extend(extra)
    cmd.extend(["-o", str(dest), url])
    subprocess.run(cmd, check=True)


def direct_download(key: str, url: str, relative: str) -> None:
    dest = RAW / relative
    expected = head_size(url)
    size = dest.stat().st_size if dest.exists() else 0
    STATE[key] = {"url": url, "dest": str(dest), "expected": expected, "status": "pending"}
    if expected and size == expected:
        update(key, status="complete", bytes=size, resumed=True)
        return
    if expected >= 1024 * 1024:
        # Small-ish files also benefit from segmented requests on the throttled
        # NCBI FTP endpoint.
        STATE.pop(key, None)
        large_download(key, url, relative, ranges=4)
        return
    update(key, status="running", bytes=size)
    try:
        curl(url, dest)
        size = dest.stat().st_size
        update(key, status="complete" if (not expected or size == expected) else "size_mismatch", bytes=size)
    except Exception as exc:
        update(key, status="failed", error=str(exc))
        raise


def range_part(url: str, part_path: Path, start: int, end: int) -> None:
    expected = end - start + 1
    if part_path.exists() and part_path.stat().st_size == expected:
        return
    curl(url, part_path, ["--range", f"{start}-{end}"])
    if part_path.stat().st_size != expected:
        raise RuntimeError(f"Part size mismatch: {part_path}")


def large_download(key: str, url: str, relative: str, ranges: int = 8) -> None:
    dest = RAW / relative
    expected = head_size(url)
    size = dest.stat().st_size if dest.exists() else 0
    STATE[key] = {"url": url, "dest": str(dest), "expected": expected, "status": "pending"}
    if expected and size == expected:
        update(key, status="complete", bytes=size, resumed=True)
        return
    update(key, status="running", expected=expected, bytes=size)
    if not expected:
        raise RuntimeError(f"No content length for {url}")
    part_dir = PARTS / key.replace("/", "__")
    part_dir.mkdir(parents=True, exist_ok=True)
    span = math.ceil(expected / ranges)
    jobs = []
    for index in range(ranges):
        start = index * span
        end = min(expected - 1, start + span - 1)
        if start <= end:
            jobs.append((index, start, end))
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(ranges, len(jobs))) as pool:
        futures = [
            pool.submit(range_part, url, part_dir / f"part{index:03d}", start, end)
            for index, start, end in jobs
        ]
        for future in concurrent.futures.as_completed(futures):
            future.result()
    temp = dest.with_suffix(dest.suffix + ".assembling")
    with temp.open("wb") as out:
        for index, _, _ in jobs:
            with (part_dir / f"part{index:03d}").open("rb") as source:
                while True:
                    block = source.read(8 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    if temp.stat().st_size != expected:
        raise RuntimeError(f"Assembly size mismatch for {dest}")
    os.replace(temp, dest)
    update(key, status="complete", bytes=expected)


def discover_h5(base: str, target_dir: Path) -> list[tuple[str, str]]:
    html = urllib.request.urlopen(base, timeout=40).read().decode("utf-8", "ignore")
    names = sorted(set(re.findall(r'href="(?:[^"/]*/)*([^"/?]+\.h5)"', html)))
    return [(f"{target_dir.name}/{name}", base + name) for name in names]


def main() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    PARTS.mkdir(parents=True, exist_ok=True)
    fast_large = [item for item in LARGE_DIRECT if "datasets.cellxgene" in item[1]]
    ncbi_large = [item for item in LARGE_DIRECT if "datasets.cellxgene" not in item[1]]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            pool.submit(large_download, key, url, key, 8)
            for key, url in fast_large
        ]
        for future in concurrent.futures.as_completed(futures):
            future.result()
    direct_files = list(SMALL_DIRECT)
    for base, target in DIRECTORY_H5:
        direct_files.extend(discover_h5(base, target))
    # Everything discovered here is below 1 GB and is downloaded with task-level parallelism.
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(direct_download, key, url, key) for key, url in direct_files]
        for future in concurrent.futures.as_completed(futures):
            future.result()
    # Large files run two at a time, each with eight parallel range requests.
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            pool.submit(
                large_download,
                key,
                url,
                key,
                16 if head_size(url) >= 2 * 1024**3 else 8,
            )
            for key, url in ncbi_large
        ]
        for future in concurrent.futures.as_completed(futures):
            future.result()
    print("ALL_DOWNLOADS_COMPLETE")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        write_state()
        print(f"DOWNLOAD_ERROR: {exc}", file=sys.stderr)
        raise
