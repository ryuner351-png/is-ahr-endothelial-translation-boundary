#!/usr/bin/env python3
"""Download all remaining GSE183852 objects concurrently with shared chunk pool."""

from __future__ import annotations

import concurrent.futures
import json
import os
import subprocess
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DEST = ROOT / "data" / "raw" / "GSE183852"
PARTS = ROOT / "data" / "download_parts_gse183852"
STATUS = ROOT / "logs" / "download_gse183852_status.json"
CURL = r"C:\Windows\system32\curl.exe"
CHUNK = 32 * 1024 * 1024
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/"

TASKS = [
    ("integrated_counts", "GSE183852_Integrated_Counts.csv.gz", BASE + "GSE183852_Integrated_Counts.csv.gz", 487475580),
    ("dcm_cells", "GSE183852_DCM_Cells.Robj.gz", BASE + "GSE183852_DCM_Cells.Robj.gz", 2235193298),
    ("dcm_nuclei", "GSE183852_DCM_Nuclei.Robj.gz", BASE + "GSE183852_DCM_Nuclei.Robj.gz", 8723631427),
    ("dcm_integrated", "GSE183852_DCM_Integrated.Robj.gz", BASE + "GSE183852_DCM_Integrated.Robj.gz", 12615118511),
]


def write(status: dict) -> None:
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(status, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def download_chunk(url: str, output: Path, start: int, end: int) -> None:
    expected = end - start + 1
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + ".tmp")
    for attempt in range(10):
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
            return
        time.sleep(min(90, 3 * (attempt + 1)))
    raise RuntimeError(f"Chunk failed: {output}")


def main() -> None:
    status = {
        key: {"name": name, "total": total, "bytes": 0, "status": "pending"}
        for key, name, _, total in TASKS
    }
    jobs = []
    task_chunks = {}
    for key, name, url, total in TASKS:
        final = DEST / name
        if final.exists() and final.stat().st_size == total:
            status[key].update(bytes=total, status="complete")
            continue
        partdir = PARTS / key
        partdir.mkdir(parents=True, exist_ok=True)
        chunks = []
        for index, start in enumerate(range(0, total, CHUNK)):
            end = min(total - 1, start + CHUNK - 1)
            path = partdir / f"part{index:04d}"
            chunks.append((index, start, end, path))
            if not (path.exists() and path.stat().st_size == end - start + 1):
                jobs.append((key, url, path, start, end))
        task_chunks[key] = chunks
        status[key]["chunks"] = len(chunks)
        status[key]["status"] = "running"
    write(status)

    with concurrent.futures.ThreadPoolExecutor(max_workers=24) as pool:
        futures = {
            pool.submit(download_chunk, url, path, start, end): (key, path)
            for key, url, path, start, end in jobs
        }
        while futures:
            for key, chunks in task_chunks.items():
                status[key]["bytes"] = sum(path.stat().st_size for _, _, _, path in chunks if path.exists())
            status["_updated"] = time.strftime("%Y-%m-%d %H:%M:%S")
            write(status)
            for future in list(futures):
                if future.done():
                    future.result()
                    del futures[future]
            time.sleep(2)

    for key, name, _, total in TASKS:
        final = DEST / name
        if final.exists() and final.stat().st_size == total:
            status[key].update(bytes=total, status="complete")
            continue
        assembling = final.with_suffix(final.suffix + ".assembling")
        with assembling.open("wb") as out:
            for _, _, _, path in task_chunks[key]:
                with path.open("rb") as source:
                    while True:
                        block = source.read(8 * 1024 * 1024)
                        if not block:
                            break
                        out.write(block)
        if assembling.stat().st_size != total:
            raise RuntimeError(f"Assembly size mismatch: {assembling}")
        os.replace(assembling, final)
        status[key].update(bytes=total, status="complete")
        write(status)
    (ROOT / "logs" / "download_gse183852_complete.flag").write_text("complete\n", encoding="utf-8")


if __name__ == "__main__":
    main()
