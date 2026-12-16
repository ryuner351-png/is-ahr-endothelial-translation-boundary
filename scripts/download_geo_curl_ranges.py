#!/usr/bin/env python3
"""Download a GEO file with resumable 256 KiB ranges across IPv4 and IPv6."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import time
import urllib.request
import urllib.error
from urllib.parse import urlparse
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--url", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--block-kib", type=int, default=256)
    parser.add_argument("--workers-per-family", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument(
        "--resolve-ip",
        action="append",
        default=[],
        help="Optional IPv4 address; use one worker stream for each supplied address.",
    )
    parser.add_argument("--github-repo")
    parser.add_argument("--github-artifact-id", type=int)
    parser.add_argument("--ipv4-only", action="store_true")
    return parser.parse_args()


def remote_size(url: str) -> int:
    request = urllib.request.Request(
        url,
        method="HEAD",
        headers={"User-Agent": "Codex-GEO-range-downloader/1.0"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return int(response.headers["Content-Length"])


def fetch_block(
    url: str,
    path: Path,
    start: int,
    end: int,
    family: int,
    timeout: int,
    resolve_host: str | None,
    resolve_ip: str | None,
) -> int:
    expected = end - start + 1
    if path.exists() and path.stat().st_size == expected:
        return expected
    temp = path.with_suffix(".tmp")
    attempt = 0
    while True:
        attempt += 1
        try:
            temp.unlink(missing_ok=True)
            command = [
                "curl.exe",
                f"-{family}",
                "-L",
                "--fail",
                "--silent",
                "--show-error",
                "--range",
                f"{start}-{end}",
                "--max-time",
                str(timeout),
                "--output",
                str(temp),
                url,
            ]
            if resolve_host and resolve_ip:
                command[-1:-1] = [
                    "--resolve",
                    f"{resolve_host}:443:{resolve_ip}",
                ]
            completed = subprocess.run(
                command,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            actual = temp.stat().st_size if temp.exists() else 0
            if completed.returncode == 0 and actual == expected:
                os.replace(temp, path)
                return expected
            detail = completed.stderr.strip()
            if actual != expected:
                detail = f"{detail}; bytes={actual}/{expected}"
            raise RuntimeError(detail or f"curl exit {completed.returncode}")
        except Exception as exc:
            delay = 8 if "503" in str(exc) or "429" in str(exc) else 1
            print(
                f"[retry] block={path.name} family=IPv{family} "
                f"attempt={attempt} sleep={delay}s error={exc}",
                flush=True,
            )
            time.sleep(delay)


def assemble(blocks: list[Path], output: Path, expected_total: int) -> None:
    temp = output.with_suffix(output.suffix + ".assembling")
    with temp.open("wb") as target:
        for block in blocks:
            with block.open("rb") as source:
                while True:
                    data = source.read(8 * 1024 * 1024)
                    if not data:
                        break
                    target.write(data)
    if temp.stat().st_size != expected_total:
        raise RuntimeError(
            f"Assembled length {temp.stat().st_size} != remote {expected_total}"
        )
    os.replace(temp, output)


def resolve_github_artifact(repo: str, artifact_id: int) -> str:
    token = subprocess.check_output(
        ["gh", "auth", "token"],
        text=True,
        encoding="utf-8",
    ).strip()
    api_url = (
        f"https://api.github.com/repos/{repo}/actions/artifacts/{artifact_id}/zip"
    )
    request = urllib.request.Request(
        api_url,
        headers={
            "Authorization": f"Bearer {token}",
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
        },
    )

    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            return None

    opener = urllib.request.build_opener(NoRedirect)
    try:
        opener.open(request, timeout=60)
    except urllib.error.HTTPError as exc:
        if exc.code in (301, 302, 303, 307, 308) and exc.headers.get("Location"):
            return exc.headers["Location"]
        raise
    raise RuntimeError("GitHub artifact endpoint did not return a signed redirect")


def main() -> int:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    parts_dir = args.output.parent / f"{args.output.name}.curlparts_multi"
    parts_dir.mkdir(parents=True, exist_ok=True)
    if args.github_repo and args.github_artifact_id:
        args.url = resolve_github_artifact(
            args.github_repo, args.github_artifact_id
        )
    total = remote_size(args.url)
    block_size = args.block_kib * 1024
    count = (total + block_size - 1) // block_size
    manifest = {
        "url": (
            "github-artifact:"
            + str(args.github_artifact_id)
            if args.github_artifact_id
            else args.url
        ),
        "output": str(args.output),
        "total_bytes": total,
        "block_bytes": block_size,
        "block_count": count,
        "workers_per_family": args.workers_per_family,
        "resolve_ips": args.resolve_ip,
    }
    manifest_path = parts_dir / "manifest.json"
    if manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        identity_keys = ("url", "total_bytes", "block_bytes", "block_count")
        if any(old.get(key) != manifest.get(key) for key in identity_keys):
            raise RuntimeError("Existing manifest does not match this download")
    else:
        manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    tasks = []
    for index in range(count):
        start = index * block_size
        end = min(total - 1, start + block_size - 1)
        if args.resolve_ip:
            family = 4
            resolve_ip = args.resolve_ip[index % len(args.resolve_ip)]
        elif args.ipv4_only:
            family = 4
            resolve_ip = None
        else:
            family = 4 if index % 2 == 0 else 6
            resolve_ip = None
        tasks.append(
            (
                parts_dir / f"block_{index:05d}",
                start,
                end,
                family,
                resolve_ip,
            )
        )

    started = time.time()
    completed_bytes = 0
    completed_count = 0
    stream_count = (
        len(args.resolve_ip)
        if args.resolve_ip
        else 1
        if args.ipv4_only
        else 2
    )
    workers = args.workers_per_family * stream_count
    resolve_host = urlparse(args.url).hostname
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(
                fetch_block,
                args.url,
                path,
                start,
                end,
                family,
                args.timeout,
                resolve_host,
                resolve_ip,
            ): (end - start + 1)
            for path, start, end, family, resolve_ip in tasks
        }
        for future in concurrent.futures.as_completed(futures):
            completed_bytes += future.result()
            completed_count += 1
            if completed_count == 1 or completed_count % 50 == 0:
                elapsed = max(time.time() - started, 0.001)
                print(
                    f"[progress] blocks={completed_count}/{count} "
                    f"bytes={completed_bytes}/{total} "
                    f"rate_kib_s={completed_bytes / 1024 / elapsed:.1f}",
                    flush=True,
                )

    blocks = [task[0] for task in tasks]
    assemble(blocks, args.output, total)
    print(f"[complete] {args.output} bytes={total}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
