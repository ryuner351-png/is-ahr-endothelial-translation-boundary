#!/usr/bin/env python3
"""Download the 14 GSE34259 Agilent raw scan files with per-file resume and length verification."""

from __future__ import annotations

import concurrent.futures
import gzip
import json
import os
import re
import subprocess
import time
from pathlib import Path


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
SERIES = PROJECT / "data/raw/GSE34259/GSE34259_series_matrix.txt.gz"
DEST_DIR = PROJECT / "data/raw/GSE34259/raw_scans"
STATUS = PROJECT / "logs/download_gse34259_samples_status.json"
WORKERS = 8


def write_status(payload):
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )


def sample_urls():
    with gzip.open(SERIES, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_supplementary_file"):
                urls = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                return [u.replace("ftp://", "https://") for u in urls]
    raise RuntimeError("No supplementary files in series matrix")


def head(url: str) -> tuple[int, str]:
    for attempt in range(1, 9):
        result = subprocess.run(
            ["curl.exe", "-L", "--fail", "--silent", "--show-error", "--head", url],
            capture_output=True,
            text=True,
        )
        if result.returncode == 0:
            size = None
            for match in re.finditer(
                r"(?im)^content-length:\s*(\d+)\s*$", result.stdout
            ):
                size = int(match.group(1))
            if size is not None:
                return url, size
        time.sleep(min(60, 3 * 2 ** min(attempt - 1, 4)))
    raise RuntimeError(f"HEAD failed: {url}")


def download(item):
    url, expected = item
    name = url.rsplit("/", 1)[1]
    final = DEST_DIR / name
    part = DEST_DIR / (name + ".part")
    print(f"START {name} expected={expected}", flush=True)
    if final.exists() and final.stat().st_size == expected:
        print(f"COMPLETE {name} resumed={expected}", flush=True)
        return {"name": name, "url": url, "expected": expected, "complete": True}

    no_progress = 0
    while True:
        current = part.stat().st_size if part.exists() else 0
        if current == expected:
            os.replace(part, final)
            print(f"COMPLETE {name} bytes={expected}", flush=True)
            return {"name": name, "url": url, "expected": expected, "complete": True}
        if current > expected:
            print(f"OVERSIZE {name} removing temporary part", flush=True)
            part.unlink()
            current = 0
        cmd = [
            "curl.exe",
            "-L",
            "--fail",
            "--silent",
            "--show-error",
            "--connect-timeout",
            "30",
            "--speed-limit",
            "512",
            "--speed-time",
            "120",
            "--retry",
            "5",
            "--retry-delay",
            "5",
            "-C",
            "-",
            "-o",
            str(part),
            url,
        ]
        subprocess.run(cmd)
        after = part.stat().st_size if part.exists() else 0
        if after > current:
            no_progress = 0
            print(f"PROGRESS {name} {after}/{expected}", flush=True)
        else:
            no_progress += 1
            delay = min(120, 5 * 2 ** min(no_progress, 5))
            print(f"RETRY {name} no_progress={no_progress} sleep={delay}", flush=True)
            time.sleep(delay)


def main():
    DEST_DIR.mkdir(parents=True, exist_ok=True)
    urls = sample_urls()
    write_status({"status": "running", "n_files": len(urls), "files": []})
    # Resolve sizes before parallel transfer; failed HEADs retry rather than guessing.
    items = [head(url) for url in urls]
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures = [pool.submit(download, item) for item in items]
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
            write_status(
                {
                    "status": "running",
                    "n_files": len(items),
                    "completed": len(results),
                    "files": sorted(results, key=lambda x: x["name"]),
                }
            )
    if not all(x["complete"] for x in results):
        raise RuntimeError("At least one file incomplete")
    total = sum(x["expected"] for x in results)
    write_status(
        {
            "status": "complete",
            "n_files": len(results),
            "completed": len(results),
            "total_bytes": total,
            "files": sorted(results, key=lambda x: x["name"]),
        }
    )
    print(
        json.dumps(
            {"status": "complete", "n_files": len(results), "total_bytes": total},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
