#!/usr/bin/env python3
"""Download all 12 paired-end FASTQ files for GSE216833 from ENA."""

from __future__ import annotations

import concurrent.futures
import json
import os
import subprocess
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DEST = ROOT / "data" / "raw" / "GSE216833" / "SRA"
PARTS = ROOT / "data" / "download_parts_tmao_sra"
STATUS = ROOT / "logs" / "download_tmao_sra_status.json"
CURL = r"C:\Windows\system32\curl.exe"
CHUNK = 16 * 1024 * 1024

SIZES = {
    "SRR22085519": (4134720121, 4217012756),
    "SRR22085520": (3957109945, 3953747720),
    "SRR22085521": (3991610017, 4038984679),
    "SRR22085522": (3968013435, 3992174581),
    "SRR22085523": (4055645415, 4035960854),
    "SRR22085524": (3992811012, 4099045321),
}

BUCKETS = {
    "SRR22085519": "019",
    "SRR22085520": "020",
    "SRR22085521": "021",
    "SRR22085522": "022",
    "SRR22085523": "023",
    "SRR22085524": "024",
}


def write(status: dict) -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(status, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def download_chunk(url: str, output: Path, start: int, end: int) -> None:
    expected = end - start + 1
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + ".tmp")
    attempt = 0
    while True:
        tmp.unlink(missing_ok=True)
        result = subprocess.run(
            [
                CURL,
                "-4",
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
        attempt += 1
        time.sleep(min(300, 3 * (attempt + 1)))


def main() -> None:
    tasks = []
    status = {}
    for run, sizes in SIZES.items():
        bucket = BUCKETS[run]
        for mate, expected in enumerate(sizes, start=1):
            key = f"{run}_{mate}"
            name = f"{run}_{mate}.fastq.gz"
            url = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR220/{bucket}/{run}/{name}"
            tasks.append((key, name, url, expected))
            status[key] = {"name": name, "run": run, "mate": mate, "total": expected, "bytes": 0, "status": "pending"}
    write(status)
    jobs = []
    task_chunks = {}
    for key, name, url, total in tasks:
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
            chunks.append((path, start, end))
            if not (path.exists() and path.stat().st_size == end - start + 1):
                jobs.append((key, url, path, start, end))
        task_chunks[key] = chunks
        status[key].update(status="running", chunks=len(chunks))
    write(status)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        futures = {
            pool.submit(download_chunk, url, path, start, end): key
            for key, url, path, start, end in jobs
        }
        while futures:
            for key, chunks in task_chunks.items():
                status[key]["bytes"] = sum(path.stat().st_size for path, _, _ in chunks if path.exists())
            status["_updated"] = time.strftime("%Y-%m-%d %H:%M:%S")
            write(status)
            for future in list(futures):
                if future.done():
                    future.result()
                    del futures[future]
            time.sleep(2)
    for key, name, _, total in tasks:
        final = DEST / name
        if final.exists() and final.stat().st_size == total:
            status[key].update(bytes=total, status="complete")
            continue
        assembling = final.with_suffix(final.suffix + ".assembling")
        with assembling.open("wb") as out:
            for path, _, _ in task_chunks[key]:
                with path.open("rb") as source:
                    while True:
                        block = source.read(16 * 1024 * 1024)
                        if not block:
                            break
                        out.write(block)
        if assembling.stat().st_size != total:
            raise RuntimeError(f"Assembly size mismatch: {assembling}")
        os.replace(assembling, final)
        status[key].update(bytes=total, status="complete")
        write(status)
    (ROOT / "logs" / "download_tmao_sra_complete.flag").write_text("complete\n", encoding="utf-8")


if __name__ == "__main__":
    main()
