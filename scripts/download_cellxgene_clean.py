#!/usr/bin/env python3
"""Single-writer chunked re-download of the two CELLxGENE ATAC files."""

from __future__ import annotations

import concurrent.futures
import json
import os
import subprocess
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DEST = ROOT / "data" / "raw" / "GSE195460_CELLxGENE"
PARTS = ROOT / "data" / "download_parts_clean"
STATUS = ROOT / "logs" / "download_cellxgene_clean_status.json"
CURL = r"C:\Windows\system32\curl.exe"
CHUNK = 32 * 1024 * 1024

TASKS = [
    (
        "snATAC_h5ad",
        "kidney_cortex_snATAC-seq_GSE195460.h5ad",
        "https://datasets.cellxgene.cziscience.com/41ae2dd6-39c6-4bd7-bcb3-1a6679916efe.h5ad",
        941159035,
    ),
    (
        "snATAC_fragments",
        "kidney_cortex_snATAC-seq_fragments.tsv.bgz",
        "https://datasets.cellxgene.cziscience.com/34f49580-3176-4d5d-b188-591474338df9-fragment.tsv.bgz",
        6121842423,
    ),
]


def write_status(data: dict) -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def download_chunk(url: str, output: Path, start: int, end: int) -> int:
    expected = end - start + 1
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + ".tmp")
    for attempt in range(8):
        tmp.unlink(missing_ok=True)
        result = subprocess.run(
            [
                CURL,
                "-L",
                "--range",
                f"{start}-{end}",
                "--speed-limit",
                "1024",
                "--speed-time",
                "90",
                "--max-time",
                "1200",
                "--silent",
                "--show-error",
                "-o",
                str(tmp),
                url,
            ]
        )
        if result.returncode == 0 and tmp.exists() and tmp.stat().st_size == expected:
            os.replace(tmp, output)
            return expected
        time.sleep(min(60, 3 * (attempt + 1)))
    raise RuntimeError(f"Unable to download chunk {start}-{end} to {output}")


def main() -> None:
    status = {}
    for key, name, url, total in TASKS:
        final = DEST / name
        if final.exists() and final.stat().st_size == total:
            status[key] = {"name": name, "total": total, "status": "complete", "bytes": total}
        else:
            status[key] = {"name": name, "total": total, "status": "pending", "bytes": 0}
    write_status(status)

    for key, name, url, total in TASKS:
        final = DEST / name
        if final.exists() and final.stat().st_size == total:
            continue
        partdir = PARTS / key
        partdir.mkdir(parents=True, exist_ok=True)
        chunks = []
        for index, start in enumerate(range(0, total, CHUNK)):
            end = min(total - 1, start + CHUNK - 1)
            chunks.append((index, start, end, partdir / f"part{index:03d}"))
        status[key]["status"] = "running"
        status[key]["chunks"] = len(chunks)
        write_status(status)
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
            futures = {
                pool.submit(download_chunk, url, path, start, end): (index, start, end, path)
                for index, start, end, path in chunks
                if not (path.exists() and path.stat().st_size == end - start + 1)
            }
            while futures:
                done_bytes = sum(
                    path.stat().st_size for _, _, _, path in chunks if path.exists()
                )
                status[key]["bytes"] = done_bytes
                status[key]["updated"] = time.strftime("%Y-%m-%d %H:%M:%S")
                write_status(status)
                for future in list(futures):
                    if future.done():
                        future.result()
                        del futures[future]
                time.sleep(2)
        assembling = final.with_suffix(final.suffix + ".assembling")
        with assembling.open("wb") as out:
            for _, _, _, path in chunks:
                with path.open("rb") as source:
                    while True:
                        block = source.read(8 * 1024 * 1024)
                        if not block:
                            break
                        out.write(block)
        if assembling.stat().st_size != total:
            raise RuntimeError(f"Assembly size mismatch: {assembling}")
        os.replace(assembling, final)
        status[key]["bytes"] = total
        status[key]["status"] = "complete"
        write_status(status)
    (ROOT / "logs" / "download_cellxgene_clean_complete.flag").write_text("complete\n", encoding="utf-8")


if __name__ == "__main__":
    main()
