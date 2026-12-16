#!/usr/bin/env python3
"""Parallel range-resumable download of the GSE27869 series matrix."""

from __future__ import annotations

import concurrent.futures
import os
import shutil
import subprocess
import time
from pathlib import Path

PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DEST = PROJECT / "data/raw/GSE27869/GSE27869_series_matrix.txt.gz"
PARTS = PROJECT / "data/download_parts_clean/gse27869_series"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE27nnn/GSE27869/matrix/GSE27869_series_matrix.txt.gz"
EXPECTED = 43_968_172
CHUNK = 4 * 1024 * 1024
WORKERS = 6


def worker(index, start, end):
    expected = end - start + 1
    part = PARTS / f"part_{index:03d}"
    part.parent.mkdir(parents=True, exist_ok=True)
    no_progress = 0
    while True:
        current = part.stat().st_size if part.exists() else 0
        if current == expected:
            print(f"COMPLETE {index} {current}", flush=True)
            return index
        if current > expected:
            part.unlink()
            current = 0
        remainder = PARTS / f"part_{index:03d}.resume"
        if remainder.exists():
            remainder.unlink()
        subprocess.run(
            [
                "curl.exe", "-L", "--fail", "--silent", "--show-error",
                "--connect-timeout", "30", "--max-time", "900",
                "--retry", "3", "--retry-delay", "2",
                "--range", f"{start + current}-{end}",
                "-o", str(remainder), URL,
            ]
        )
        got = remainder.stat().st_size if remainder.exists() else 0
        if got > 0 and got <= expected - current:
            with part.open("ab") as out, remainder.open("rb") as inp:
                shutil.copyfileobj(inp, out, length=1024 * 1024)
            no_progress = 0
            print(f"PROGRESS {index} {part.stat().st_size}/{expected}", flush=True)
        else:
            no_progress += 1
            delay = min(60, 3 * 2 ** min(no_progress, 5))
            print(f"RETRY {index} wait={delay}", flush=True)
            time.sleep(delay)
        if remainder.exists():
            remainder.unlink()


def main():
    PARTS.mkdir(parents=True, exist_ok=True)
    chunks = []
    start, index = 0, 0
    while start < EXPECTED:
        end = min(EXPECTED - 1, start + CHUNK - 1)
        chunks.append((index, start, end))
        start, index = end + 1, index + 1
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures = [pool.submit(worker, *chunk) for chunk in chunks]
        for future in concurrent.futures.as_completed(futures):
            future.result()
    assembling = DEST.with_suffix(DEST.suffix + ".assembling")
    with assembling.open("wb") as out:
        for index, start, end in chunks:
            part = PARTS / f"part_{index:03d}"
            if part.stat().st_size != end - start + 1:
                raise RuntimeError(f"Part size mismatch: {part}")
            with part.open("rb") as inp:
                shutil.copyfileobj(inp, out, length=4 * 1024 * 1024)
        out.flush()
        os.fsync(out.fileno())
    if assembling.stat().st_size != EXPECTED:
        raise RuntimeError("Assembled size mismatch")
    os.replace(assembling, DEST)
    print("DOWNLOAD_COMPLETE", DEST, DEST.stat().st_size)


if __name__ == "__main__":
    main()
