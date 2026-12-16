#!/usr/bin/env python3
"""Resumable parallel HTTP Range downloader with per-chunk byte validation."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import sys
import threading
import time
import urllib.request
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--url", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--chunk-mib", type=int, default=16)
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("--timeout", type=int, default=180)
    return parser.parse_args()


def remote_size(url: str) -> int:
    request = urllib.request.Request(
        url,
        method="HEAD",
        headers={"User-Agent": "Codex-GEO-resumable-downloader/1.0"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        size = int(response.headers["Content-Length"])
        if response.headers.get("Accept-Ranges", "").lower() != "bytes":
            raise RuntimeError("Server did not advertise byte-range support")
        return size


def download_chunk(
    url: str,
    part_path: Path,
    start: int,
    end: int,
    timeout: int,
    stop_event: threading.Event,
) -> int:
    expected = end - start + 1
    if part_path.exists() and part_path.stat().st_size == expected:
        return expected

    temp_path = part_path.with_suffix(part_path.suffix + ".tmp")
    attempt = 0
    while not stop_event.is_set():
        attempt += 1
        try:
            existing = temp_path.stat().st_size if temp_path.exists() else 0
            if existing > expected:
                temp_path.unlink()
                existing = 0
            if existing == expected:
                os.replace(temp_path, part_path)
                return expected
            request_start = start + existing
            # NCBI connections are more reliable with bounded subrange requests.
            # Resume from the exact byte after any completed subrange.
            request_end = min(end, request_start + 256 * 1024 - 1)
            request = urllib.request.Request(
                url,
                headers={
                    "Range": f"bytes={request_start}-{request_end}",
                    "User-Agent": "Codex-GEO-resumable-downloader/1.0",
                },
                method="GET",
            )
            with urllib.request.urlopen(request, timeout=timeout) as response:
                content_range = response.headers.get("Content-Range", "")
                expected_range = f"bytes {request_start}-{request_end}/"
                if response.status != 206 or not content_range.startswith(expected_range):
                    raise RuntimeError(
                        f"Unexpected range response {response.status}: {content_range!r}"
                    )
                written = existing
                with temp_path.open("ab") as handle:
                    while True:
                        if stop_event.is_set():
                            raise InterruptedError("worker interrupted")
                        block = response.read(1024 * 1024)
                        if block:
                            handle.write(block)
                            written += len(block)
                        else:
                            break
                if written == expected:
                    os.replace(temp_path, part_path)
                    return expected
                if written > existing:
                    attempt = 0
                    continue
                raise RuntimeError(f"No progress: wrote {written}, expected {expected}")
        except Exception as exc:
            code = getattr(exc, "code", None)
            delay = 1 if code is None else min(20, 2 ** min(attempt - 1, 4))
            print(
                f"[retry] chunk={part_path.name} attempt={attempt} "
                f"sleep={delay}s error={exc}",
                flush=True,
            )
            stop_event.wait(delay)
    raise InterruptedError("download stopped")


def assemble(parts: list[Path], output: Path) -> None:
    temp_output = output.with_suffix(output.suffix + ".assembling")
    with temp_output.open("wb") as target:
        for part in parts:
            with part.open("rb") as source:
                while True:
                    block = source.read(8 * 1024 * 1024)
                    if not block:
                        break
                    target.write(block)
    os.replace(temp_output, output)


def main() -> int:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    parts_dir = args.output.parent / f"{args.output.name}.parts"
    parts_dir.mkdir(parents=True, exist_ok=True)

    total = remote_size(args.url)
    chunk_size = args.chunk_mib * 1024 * 1024
    count = (total + chunk_size - 1) // chunk_size
    manifest_path = parts_dir / "manifest.json"
    manifest = {
        "url": args.url,
        "output": str(args.output),
        "total_bytes": total,
        "chunk_bytes": chunk_size,
        "chunk_count": count,
    }
    if manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if (
            old.get("total_bytes") == total
            and old.get("chunk_bytes") == chunk_size
            and old.get("url") == args.url
        ):
            pass
        else:
            raise RuntimeError("Existing part manifest does not match this download")
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    work = []
    for index in range(count):
        start = index * chunk_size
        end = min(total - 1, start + chunk_size - 1)
        work.append((index, parts_dir / f"part_{index:05d}", start, end))

    stop_event = threading.Event()
    completed = 0
    completed_bytes = 0
    started = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        future_map = {
            pool.submit(
                download_chunk,
                args.url,
                part_path,
                start,
                end,
                args.timeout,
                stop_event,
            ): expected
            for _, part_path, start, end in work
            for expected in [end - start + 1]
        }
        try:
            for future in concurrent.futures.as_completed(future_map):
                expected = future_map[future]
                future.result()
                completed += 1
                completed_bytes += expected
                elapsed = max(time.time() - started, 0.001)
                if completed == 1 or completed % 4 == 0 or completed == count:
                    gib = completed_bytes / 1024**3
                    print(
                        f"[progress] chunks={completed}/{count} "
                        f"bytes={completed_bytes}/{total} "
                        f"rate_mib_s={completed_bytes / 1024**2 / elapsed:.2f}",
                        flush=True,
                    )
        except BaseException:
            stop_event.set()
            raise

    if completed != count:
        raise RuntimeError(f"Only {completed}/{count} chunks completed")
    parts = [item[1] for item in work]
    if sum(path.stat().st_size for path in parts) != total:
        raise RuntimeError("Assembled chunk lengths do not match remote total")
    assemble(parts, args.output)
    if args.output.stat().st_size != total:
        raise RuntimeError("Final file length mismatch")
    print(f"[complete] output={args.output} bytes={total}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
