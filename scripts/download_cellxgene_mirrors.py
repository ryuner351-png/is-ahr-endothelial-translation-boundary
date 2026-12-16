#!/usr/bin/env python3
"""Independent resumable downloader for the curated kidney single-cell files."""

from __future__ import annotations

import concurrent.futures
import json
import os
import subprocess
import time
import urllib.request
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DEST = ROOT / "data" / "raw" / "GSE195460_CELLxGENE"
STATUS = ROOT / "logs" / "download_cellxgene_status.json"
CURL = r"C:\Windows\system32\curl.exe"

TASKS = [
    (
        "snRNA-seq",
        "kidney_cortex_snRNA-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/473d2e1c-a579-4682-96aa-b5b166d7b23e.h5ad",
        403168674,
    ),
    (
        "snATAC-seq",
        "kidney_cortex_snATAC-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/41ae2dd6-39c6-4bd7-bcb3-1a6679916efe.h5ad",
        941159035,
    ),
    (
        "snATAC-fragments",
        "kidney_cortex_snATAC-seq_fragments.tsv.bgz",
        "https://datasets.cellxgene.cziscience.com/34f49580-3176-4d5d-b188-591474338df9-fragment.tsv.bgz",
        6121842423,
    ),
]


def size(url: str) -> int:
    for attempt in range(6):
        try:
            request = urllib.request.Request(url, method="HEAD")
            with urllib.request.urlopen(request, timeout=30) as response:
                return int(response.headers.get("Content-Length", "0"))
        except Exception:
            time.sleep(2 ** attempt)
    return 0


def write(status: dict) -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(status, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def download(label: str, name: str, url: str, expected: int) -> None:
    out = DEST / name
    out.parent.mkdir(parents=True, exist_ok=True)
    current = out.stat().st_size if out.exists() else 0
    key = label
    # Each worker receives a local copy; progress is written atomically by main polling.
    if expected and current == expected:
        return
    while True:
        before = out.stat().st_size if out.exists() else 0
        subprocess.run(
            [
                CURL,
                "-L",
                "-C",
                "-",
                "--speed-limit",
                "1024",
                "--speed-time",
                "60",
                "--max-time",
                "3600",
                "--retry",
                "8",
                "--retry-delay",
                "3",
                "--silent",
                "--show-error",
                "-o",
                str(out),
                url,
            ]
        )
        after = out.stat().st_size if out.exists() else 0
        if expected and after == expected:
            return
        if after == before:
            time.sleep(10)


def main() -> None:
    status = {
        label: {"file": name, "url": url, "expected": expected, "status": "pending"}
        for label, name, url, expected in TASKS
    }
    write(status)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futures = {}
        for label, name, url, expected in TASKS:
            out = DEST / name
            if out.exists() and out.stat().st_size == status[label]["expected"]:
                status[label]["status"] = "complete"
                continue
            status[label]["status"] = "running"
            futures[pool.submit(download, label, name, url, expected)] = label
        write(status)
        while futures:
            for future in list(futures):
                label = futures[future]
                file_path = DEST / next(name for l, name, _, _ in TASKS if l == label)
                current = file_path.stat().st_size if file_path.exists() else 0
                status[label]["bytes"] = current
                status[label]["updated"] = time.strftime("%Y-%m-%d %H:%M:%S")
                if future.done():
                    exc = future.exception()
                    status[label]["status"] = "failed" if exc else "complete"
                    if exc:
                        status[label]["error"] = str(exc)
                    del futures[future]
            write(status)
            time.sleep(10)
    write(status)
    (ROOT / "logs" / "download_cellxgene_complete.flag").write_text("complete\n", encoding="utf-8")


if __name__ == "__main__":
    main()
