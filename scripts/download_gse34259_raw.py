#!/usr/bin/env python3
"""Parallel, range-resumable download of GSE34259_RAW.tar with byte verification."""

from __future__ import annotations

import concurrent.futures
import json
import os
import shutil
import subprocess
import tarfile
import time
from pathlib import Path


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DEST = PROJECT / "data/raw/GSE34259/GSE34259_RAW.tar"
PARTS = PROJECT / "data/download_parts_clean/gse34259_raw"
STATUS = PROJECT / "logs/download_gse34259_raw_status.json"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE34nnn/GSE34259/suppl/GSE34259_RAW.tar"
EXPECTED = 128_870_400
CHUNK = 4 * 1024 * 1024
WORKERS = 8


def write_status(payload):
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )


def download_chunk(index: int, start: int, end: int) -> dict:
    expected = end - start + 1
    part = PARTS / f"part_{index:03d}"
    part.parent.mkdir(parents=True, exist_ok=True)
    no_progress = 0
    while True:
        current = part.stat().st_size if part.exists() else 0
        if current == expected:
            print(
                f"CHUNK_COMPLETE index={index} bytes={expected} range={start}-{end}",
                flush=True,
            )
            return {"index": index, "start": start, "end": end, "bytes": expected}
        if current > expected:
            part.unlink()
            current = 0
        remaining_start = start + current
        remainder = PARTS / f"part_{index:03d}.resume"
        if remainder.exists():
            remainder.unlink()
        cmd = [
            "curl.exe",
            "--http1.1",
            "-L",
            "--fail",
            "--silent",
            "--show-error",
            "--connect-timeout",
            "30",
            "--speed-limit",
            "1024",
            "--speed-time",
            "60",
            "--retry",
            "5",
            "--retry-delay",
            "3",
            "-r",
            f"{remaining_start}-{end}",
            "-o",
            str(remainder),
            URL,
        ]
        subprocess.run(cmd)
        got = remainder.stat().st_size if remainder.exists() else 0
        if got > 0 and got <= expected - current:
            with part.open("ab") as out, remainder.open("rb") as inp:
                shutil.copyfileobj(inp, out, length=1024 * 1024)
            after = part.stat().st_size
        else:
            after = current
        if remainder.exists():
            remainder.unlink()
        if after > current:
            no_progress = 0
            print(
                f"CHUNK_PROGRESS index={index} bytes={after}/{expected}",
                flush=True,
            )
        else:
            no_progress += 1
            delay = min(60, 3 * 2 ** min(no_progress, 5))
            print(
                f"CHUNK_RETRY index={index} no_progress={no_progress} sleep={delay}",
                flush=True,
            )
            time.sleep(delay)


def verify_tar(path: Path) -> dict:
    with tarfile.open(path, "r:") as tf:
        members = tf.getmembers()
    names = [m.name for m in members]
    cel = [n for n in names if n.lower().endswith(".cel.gz") or ".cel." in n.lower()]
    return {
        "tar_readable": True,
        "member_count": len(members),
        "cel_member_count": len(cel),
        "members": names,
    }


def main():
    DEST.parent.mkdir(parents=True, exist_ok=True)
    PARTS.mkdir(parents=True, exist_ok=True)
    if DEST.exists() and DEST.stat().st_size == EXPECTED:
        verification = verify_tar(DEST)
        write_status(
            {
                "url": URL,
                "dest": str(DEST),
                "expected_bytes": EXPECTED,
                "bytes": DEST.stat().st_size,
                "status": "complete",
                **verification,
            }
        )
        print(json.dumps(verification, indent=2))
        return

    chunks = []
    start = 0
    index = 0
    while start < EXPECTED:
        end = min(EXPECTED - 1, start + CHUNK - 1)
        chunks.append((index, start, end))
        start = end + 1
        index += 1
    write_status(
        {
            "url": URL,
            "dest": str(DEST),
            "expected_bytes": EXPECTED,
            "chunk_size": CHUNK,
            "workers": WORKERS,
            "status": "running",
        }
    )
    completed = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures = [
            pool.submit(download_chunk, index, start, end)
            for index, start, end in chunks
        ]
        for future in concurrent.futures.as_completed(futures):
            future.result()
            completed += 1
            print(f"PROGRESS chunks={completed}/{len(chunks)}", flush=True)

    changed = False
    for index, start, end in chunks:
        part = PARTS / f"part_{index:03d}"
        expected = end - start + 1
        actual = part.stat().st_size if part.exists() else -1
        if actual != expected:
            raise RuntimeError(
                f"Part verification failed index={index}: {actual} != {expected}"
            )
        changed = True

    assembling = DEST.with_suffix(DEST.suffix + ".assembling")
    if assembling.exists():
        assembling.unlink()
    with assembling.open("wb") as out:
        for index, _, _ in chunks:
            with (PARTS / f"part_{index:03d}").open("rb") as inp:
                shutil.copyfileobj(inp, out, length=4 * 1024 * 1024)
        out.flush()
        os.fsync(out.fileno())
    if assembling.stat().st_size != EXPECTED:
        raise RuntimeError(
            f"Assembled size mismatch: {assembling.stat().st_size} != {EXPECTED}"
        )
    os.replace(assembling, DEST)
    verification = verify_tar(DEST)
    write_status(
        {
            "url": URL,
            "dest": str(DEST),
            "expected_bytes": EXPECTED,
            "bytes": DEST.stat().st_size,
            "status": "complete",
            "assembled_from_verified_chunks": changed,
            **verification,
        }
    )
    print(json.dumps(verification, indent=2), flush=True)


if __name__ == "__main__":
    main()
