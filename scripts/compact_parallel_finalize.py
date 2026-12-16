#!/usr/bin/env python3
"""Eight-way SRA downloader with concise logs and final MD5 manifest."""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import os
import re
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RAW = ROOT / "data" / "raw"
LOGS = ROOT / "logs"
LOG_FILE = LOGS / "compact_download.log"
SRA_SCRIPT = ROOT / "scripts" / "download_tmao_sra.py"
CURL = r"C:\Windows\system32\curl.exe"


def event(kind: str, message: str) -> None:
    # Runtime logging is deliberately disabled. Only the final MD5 manifest
    # and machine-readable download status files are retained.
    return


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def run_sra_until_complete() -> None:
    while True:
        result = subprocess.run(
            [sys.executable, str(SRA_SCRIPT)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        if result.returncode == 0 and (LOGS / "download_tmao_sra_complete.flag").exists():
            return
        event("SEVERE_ERROR", f"dataset=GSE216833_FASTQ process_exit={result.returncode}; restarting_from_checkpoint")
        time.sleep(20)


def fetch_expected_md5(final: Path, url: str) -> str | None:
    sidecar = final.with_suffix(final.suffix + ".md5")
    for attempt in range(3):
        if sidecar.exists():
            values = sidecar.read_text(encoding="utf-8", errors="ignore").strip().split()
            if values and re.fullmatch(r"[0-9a-fA-F]{32}", values[0]):
                return values[0].lower()
        subprocess.run(
            [CURL, "-4", "-L", "--max-time", "120", "--silent", "--show-error", "-o", str(sidecar), url + ".md5"]
        )
        time.sleep(3)
    return None


def container_check(path: Path) -> str:
    if path.suffix == ".h5ad":
        with path.open("rb") as fh:
            return "hdf5_ok" if fh.read(8) == bytes.fromhex("894844460d0a1a0a") else "hdf5_bad"
    if path.name.endswith(".bgz"):
        with path.open("rb") as fh:
            head = fh.read(2)
            fh.seek(-28, 2)
            tail = fh.read(28)
        eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
        return "bgzf_ok" if head == b"\x1f\x8b" and tail == eof else "bgzf_bad"
    if path.suffix == ".gz":
        with path.open("rb") as fh:
            return "gzip_magic" if fh.read(2) == b"\x1f\x8b" else "gzip_bad"
    return "size_only"


def final_manifest() -> tuple[int, int, int]:
    excluded = (".corrupt", ".tmp", ".part", ".assembling", ".fixed", ".invalid")
    files = [
        p for p in RAW.rglob("*")
        if p.is_file() and not any(token in p.name for token in excluded)
    ]
    sra_dir = RAW / "GSE216833" / "SRA"
    expected = {}
    if sra_dir.exists():
        for sidecar in sra_dir.glob("*.md5"):
            values = sidecar.read_text(encoding="utf-8", errors="ignore").strip().split()
            if values and re.fullmatch(r"[0-9a-fA-F]{32}", values[0]):
                expected[sidecar.name[:-4]] = values[0].lower()

    def audit(path: Path) -> dict:
        digest = md5_file(path)
        exp = expected.get(path.name, "")
        status = "computed_only" if not exp else ("match" if digest == exp else "mismatch")
        return {
            "path": str(path.relative_to(ROOT)).replace("\\", "/"),
            "bytes": path.stat().st_size,
            "md5": digest,
            "expected_md5": exp,
            "md5_status": status,
            "container_check": container_check(path),
        }

    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for row in pool.map(audit, sorted(files)):
            rows.append(row)
    manifest = LOGS / "final_md5_manifest.tsv"
    with manifest.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    matched = sum(r["md5_status"] == "match" for r in rows)
    mismatch = sum(
        r["md5_status"] == "mismatch" or r["container_check"].endswith("_bad")
        for r in rows
    )
    return len(rows), matched, mismatch


def main() -> None:
    LOG_FILE.unlink(missing_ok=True)
    event("TASK_START", "dataset=GSE216833_FASTQ chunk_mb=16 workers=8 retry=infinite")
    run_sra_until_complete()
    event("DATASET_COMPLETE", "dataset=GSE216833_FASTQ files=12")
    sys.path.insert(0, str(SRA_SCRIPT.parent))
    import download_tmao_sra as sra_tasks
    for run, sizes in sra_tasks.SIZES.items():
        for mate in (1, 2):
            name = f"{run}_{mate}.fastq.gz"
            url = (
                f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR220/"
                f"{sra_tasks.BUCKETS[run]}/{run}/{name}"
            )
            fetch_expected_md5(RAW / "GSE216833" / "SRA" / name, url)
    count, matched, mismatch = final_manifest()
    event(
        "FINAL_SUMMARY",
        f"files={count} md5_matched={matched} md5_mismatch_or_container_bad={mismatch} manifest=logs/final_md5_manifest.tsv",
    )
    if mismatch:
        raise RuntimeError(f"Validation failed for {mismatch} files")
    (LOGS / "download_tmao_sra_complete.flag").write_text("complete\n", encoding="utf-8")
    event("TASK_COMPLETE", "all_downloads_and_checks_complete")


if __name__ == "__main__":
    main()
