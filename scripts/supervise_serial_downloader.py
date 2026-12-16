#!/usr/bin/env python3
"""Keep serial_research_downloader.py alive until its final completion flag."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
LOGS = ROOT / "logs"
SCRIPT = ROOT / "scripts" / "serial_research_downloader.py"
FLAG = LOGS / "serial_download_complete.flag"
STATUS = LOGS / "serial_supervisor_status.json"


def running() -> bool:
    command = (
        "Get-CimInstance Win32_Process -Filter \"Name='python.exe'\" | "
        "Where-Object {$_.CommandLine -like '*serial_research_downloader.py*'} | "
        "Select-Object -First 1 -ExpandProperty ProcessId"
    )
    result = subprocess.run(
        ["powershell", "-NoProfile", "-Command", command],
        capture_output=True,
        text=True,
    )
    return bool(result.stdout.strip())


def launch() -> None:
    out = (LOGS / "serial_download_stdout.log").open("ab")
    err = (LOGS / "serial_download_stderr.log").open("ab")
    subprocess.Popen(
        [sys.executable, str(SCRIPT)],
        stdout=out,
        stderr=err,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )


def write_status(data: dict) -> None:
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def main() -> None:
    while True:
        complete = FLAG.exists()
        is_running = running()
        if not complete and not is_running:
            launch()
            time.sleep(2)
            is_running = running()
        write_status(
            {
                "complete": complete,
                "running": is_running,
                "script": str(SCRIPT),
                "updated": time.strftime("%Y-%m-%d %H:%M:%S"),
            }
        )
        if complete:
            return
        time.sleep(30)


if __name__ == "__main__":
    main()
