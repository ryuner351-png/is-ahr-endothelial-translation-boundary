#!/usr/bin/env python3
"""Serial, resumable, MD5-audited dataset downloader.

Datasets are processed one at a time. Within one dataset, up to eight 16 MB
chunks may download concurrently. Chunk failures are retried indefinitely.
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RAW = ROOT / "data" / "raw"
SERIAL_PARTS = ROOT / "data" / "download_parts_serial"
LOGS = ROOT / "logs"
LOG_FILE = LOGS / "serial_download.log"
CURL = r"C:\Windows\system32\curl.exe"
CHUNK = 16 * 1024 * 1024
# The ENA endpoint drops requests when many Range streams run concurrently.
# Two streams were the highest stable setting during connectivity testing.
WORKERS = 2

GSE_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183852/suppl/"
GSE183852 = [
    ("integrated_counts", "GSE183852_Integrated_Counts.csv.gz", GSE_BASE + "GSE183852_Integrated_Counts.csv.gz", 487475580),
    ("dcm_cells", "GSE183852_DCM_Cells.Robj.gz", GSE_BASE + "GSE183852_DCM_Cells.Robj.gz", 2235193298),
    ("dcm_nuclei", "GSE183852_DCM_Nuclei.Robj.gz", GSE_BASE + "GSE183852_DCM_Nuclei.Robj.gz", 8723631427),
    ("dcm_integrated", "GSE183852_DCM_Integrated.Robj.gz", GSE_BASE + "GSE183852_DCM_Integrated.Robj.gz", 12615118511),
]

SRA_SIZES = {
    "SRR22085519": (4134720121, 4217012756),
    "SRR22085520": (3957109945, 3953747720),
    "SRR22085521": (3991610017, 4038984679),
    "SRR22085522": (3968013435, 3992174581),
    "SRR22085523": (4055645415, 4035960854),
    "SRR22085524": (3992811012, 4099045321),
}
SRA_BUCKETS = {
    "SRR22085519": "019",
    "SRR22085520": "020",
    "SRR22085521": "021",
    "SRR22085522": "022",
    "SRR22085523": "023",
    "SRR22085524": "024",
}


def now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def event(kind: str, message: str) -> None:
    LOG_FILE.parent.mkdir(parents=True, exist_ok=True)
    with LOG_FILE.open("a", encoding="utf-8") as fh:
        fh.write(f"[{now()}] {kind} {message}\n")


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def part_valid(path: Path, expected: int) -> bool:
    if not path.exists() or path.stat().st_size != expected:
        return False
    sidecar = path.with_suffix(path.suffix + ".md5")
    digest = md5_file(path)
    if sidecar.exists():
        return sidecar.read_text(encoding="ascii").strip().split()[0] == digest
    sidecar.write_text(f"{digest}  {path.name}\n", encoding="ascii")
    return True


def chunk_download(
    dataset: str,
    key: str,
    url: str,
    output: Path,
    start: int,
    end: int,
) -> None:
    expected = end - start + 1
    if part_valid(output, expected):
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + ".tmp")
    attempt = 0
    while True:
        attempt += 1
        tmp.unlink(missing_ok=True)
        result = subprocess.run(
            [
                CURL,
                "-4",
                "-L",
                "--range",
                f"{start}-{end}",
                "--speed-limit",
                "512",
                "--speed-time",
                "120",
                "--max-time",
                "1800",
                "--silent",
                "--show-error",
                "-o",
                str(tmp),
                url,
            ]
        )
        if result.returncode == 0 and tmp.exists() and tmp.stat().st_size == expected:
            digest = md5_file(tmp)
            os.replace(tmp, output)
            output.with_suffix(output.suffix + ".md5").write_text(
                f"{digest}  {output.name}\n", encoding="ascii"
            )
            event(
                "CHUNK_COMPLETE",
                f"dataset={dataset} item={key} chunk={start}-{end} md5={digest[:8]}",
            )
            return
        if attempt % 20 == 0:
            event(
                "SEVERE_ERROR",
                f"dataset={output.parent.parent.name} chunk={start}-{end} attempts={attempt}",
            )
        time.sleep(min(300, 5 * (attempt + 1)))


def migrate_32m_gse(key: str) -> None:
    old = ROOT / "data" / "download_parts_gse183852" / key
    new = SERIAL_PARTS / "GSE183852" / key
    if not old.exists():
        return
    new.mkdir(parents=True, exist_ok=True)
    for source in sorted(old.glob("part*")):
        if source.suffix == ".tmp" or source.stat().st_size != 2 * CHUNK:
            continue
        match = re.fullmatch(r"part(\d+)", source.name)
        if not match:
            continue
        index = int(match.group(1))
        with source.open("rb") as fh:
            for half in (0, 1):
                target = new / f"part{index * 2 + half:05d}"
                if part_valid(target, CHUNK):
                    continue
                tmp = target.with_suffix(target.suffix + ".tmp")
                fh.seek(half * CHUNK)
                with tmp.open("wb") as out:
                    remaining = CHUNK
                    while remaining:
                        block = fh.read(min(8 * 1024 * 1024, remaining))
                        if not block:
                            break
                        out.write(block)
                        remaining -= len(block)
                if tmp.stat().st_size == CHUNK:
                    digest = md5_file(tmp)
                    os.replace(tmp, target)
                    target.with_suffix(target.suffix + ".md5").write_text(
                        f"{digest}  {target.name}\n", encoding="ascii"
                    )
                else:
                    tmp.unlink(missing_ok=True)


def expected_md5_from_sidecar(url: str, dest: Path) -> str | None:
    sidecar = dest.with_suffix(dest.suffix + ".md5")
    if sidecar.exists():
        value = sidecar.read_text(encoding="utf-8", errors="ignore").strip().split()
        if value and re.fullmatch(r"[0-9a-fA-F]{32}", value[0]):
            return value[0].lower()
    # The ENA .md5 endpoint currently returns 404 HTML for these runs and can
    # stall for minutes. Do not let an unavailable optional sidecar block the
    # actual data download; final MD5s are still computed locally.
    return None


def download_task(
    dataset: str,
    key: str,
    name: str,
    url: str,
    total: int,
    dest_dir: Path,
    part_dir: Path,
    expected_md5: str | None = None,
) -> Path:
    final = dest_dir / name
    if final.exists() and final.stat().st_size == total:
        if not expected_md5 or md5_file(final) == expected_md5:
            return final
    part_dir.mkdir(parents=True, exist_ok=True)
    chunks = []
    for index, start in enumerate(range(0, total, CHUNK)):
        end = min(total - 1, start + CHUNK - 1)
        chunks.append((part_dir / f"part{index:05d}", start, end))
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures = {
            pool.submit(
                chunk_download,
                dataset,
                key,
                url,
                path,
                start,
                end,
            ): path
            for path, start, end in chunks
            if not part_valid(path, end - start + 1)
        }
        for future in concurrent.futures.as_completed(futures):
            future.result()
    assembling = final.with_suffix(final.suffix + ".assembling")
    with assembling.open("wb") as out:
        for path, _, _ in chunks:
            if not part_valid(path, path.stat().st_size):
                raise RuntimeError(f"Chunk validation failed: {path}")
            with path.open("rb") as source:
                while True:
                    block = source.read(16 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    if assembling.stat().st_size != total:
        raise RuntimeError(f"Assembled size mismatch: {assembling}")
    os.replace(assembling, final)
    return final


def run_gse183852() -> None:
    event("DATASET_START", "dataset=GSE183852 files=4 chunk_mb=16")
    dest = RAW / "GSE183852"
    for key, name, url, total in GSE183852:
        migrate_32m_gse(key)
        download_task(
            "GSE183852",
            key,
            name,
            url,
            total,
            dest,
            SERIAL_PARTS / "GSE183852" / key,
        )
    event("DATASET_COMPLETE", "dataset=GSE183852 files=4")


def sra_tasks():
    for run, sizes in SRA_SIZES.items():
        for mate, total in enumerate(sizes, start=1):
            key = f"{run}_{mate}"
            name = f"{run}_{mate}.fastq.gz"
            url = (
                f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR220/"
                f"{SRA_BUCKETS[run]}/{run}/{name}"
            )
            yield key, name, url, total


def run_tmao_sra() -> None:
    event("DATASET_START", "dataset=GSE216833_FASTQ files=12 chunk_mb=16")
    dest = RAW / "GSE216833" / "SRA"
    part_root = ROOT / "data" / "download_parts_tmao_sra"
    for key, name, url, total in sra_tasks():
        expected = expected_md5_from_sidecar(url, dest / name)
        attempt = 0
        while True:
            final = download_task(
                "GSE216833_FASTQ",
                key,
                name,
                url,
                total,
                dest,
                part_root / key,
                expected_md5=expected,
            )
            if not expected or md5_file(final) == expected:
                break
            attempt += 1
            event(
                "SEVERE_ERROR",
                f"dataset=GSE216833_FASTQ file={name} md5_mismatch retry={attempt}",
            )
            invalid = final.with_suffix(final.suffix + f".invalid{attempt}")
            os.replace(final, invalid)
            safe = (ROOT / "data" / "download_parts_tmao_sra_retry" / f"{key}_{attempt}").resolve()
            if str(safe).startswith(str(ROOT.resolve())):
                shutil.rmtree(safe, ignore_errors=True)
            part_root = ROOT / "data" / "download_parts_tmao_sra_retry"
    event("DATASET_COMPLETE", "dataset=GSE216833_FASTQ files=12")


def container_check(path: Path) -> str:
    if path.suffix == ".h5ad":
        with path.open("rb") as fh:
            return "hdf5_ok" if fh.read(8) == bytes.fromhex("894844460d0a1a0a") else "hdf5_bad"
    if path.name.endswith(".bgz"):
        with path.open("rb") as fh:
            head = fh.read(4)
            fh.seek(-28, 2)
            tail = fh.read(28)
        eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
        return "bgzf_ok" if head[:2] == b"\x1f\x8b" and tail == eof else "bgzf_bad"
    if path.suffix == ".gz":
        with path.open("rb") as fh:
            return "gzip_magic" if fh.read(2) == b"\x1f\x8b" else "gzip_bad"
    return "size_only"


def final_md5_manifest() -> tuple[int, int]:
    event("VALIDATION_START", "scope=all_final_raw_files md5=true")
    excluded_parts = (".corrupt", ".tmp", ".part", ".assembling", ".fixed", ".invalid")
    files = [
        p for p in RAW.rglob("*")
        if p.is_file() and not any(x in p.name for x in excluded_parts)
    ]
    expected_sra = {}
    for key, name, url, _ in sra_tasks():
        dest_md5 = RAW / "GSE216833" / "SRA" / (name + ".md5")
        if dest_md5.exists():
            values = dest_md5.read_text(encoding="utf-8", errors="ignore").strip().split()
            if values and re.fullmatch(r"[0-9a-fA-F]{32}", values[0]):
                expected_sra[name] = values[0].lower()

    def audit(path: Path):
        digest = md5_file(path)
        expected = expected_sra.get(path.name, "")
        status = "computed_only" if not expected else ("match" if digest == expected else "mismatch")
        return {
            "path": str(path.relative_to(ROOT)).replace("\\", "/"),
            "bytes": path.stat().st_size,
            "md5": digest,
            "expected_md5": expected,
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
    mismatch = sum(r["md5_status"] == "mismatch" or r["container_check"].endswith("_bad") for r in rows)
    event(
        "FINAL_SUMMARY",
        f"files={len(rows)} md5_matched={matched} computed_only={sum(r['md5_status']=='computed_only' for r in rows)} mismatches={mismatch} manifest={manifest}",
    )
    return len(rows), mismatch


def main() -> None:
    resuming = LOG_FILE.exists()
    event(
        "TASK_RESUME" if resuming else "TASK_START",
        f"mode=serial datasets=GSE183852,GSE216833_FASTQ chunk_mb=16 workers={WORKERS}",
    )
    run_gse183852()
    run_tmao_sra()
    count, mismatch = final_md5_manifest()
    if mismatch:
        raise RuntimeError(f"Final MD5/container validation failed for {mismatch} files")
    event("TASK_COMPLETE", f"datasets=2 files_validated={count}")
    (LOGS / "serial_download_complete.flag").write_text("complete\n", encoding="utf-8")


if __name__ == "__main__":
    main()
