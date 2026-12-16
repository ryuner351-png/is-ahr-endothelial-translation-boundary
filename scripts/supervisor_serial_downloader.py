#!/usr/bin/env python3
"""Supervisor for serial_research_downloader.py.

Polls every 30s. If the downloader is not running and the completion flag
does not exist, relaunch it (the downloader resumes from validated chunks).
Status is written to logs/serial_supervisor_status.json.
"""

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
COMPLETE_FLAG = LOGS / "serial_download_complete.flag"
STATUS = LOGS / "serial_supervisor_status.json"
POLL_SECONDS = 30
MATCH = "serial_research_downloader.py"
PS_EXE = r"C:\Windows\System32\WindowsPowerShell\v1.0\powershell.exe"


def is_running() -> int | None:
    command = (
        "Get-CimInstance Win32_Process -Filter \"Name='python.exe' OR Name='pythonw.exe'\" | "
        f"Where-Object {{$_.CommandLine -like '*{MATCH}*'}} | "
        "Select-Object -First 1 -ExpandProperty ProcessId"
    )
    result = subprocess.run(
        [PS_EXE, "-NoProfile", "-Command", command],
        capture_output=True,
        text=True,
    )
    pid = result.stdout.strip()
    return int(pid) if pid.isdigit() else None


def relaunch() -> None:
    out = (LOGS / "serial_supervisor_stdout.log").open("ab")
    err = (LOGS / "serial_supervisor_stderr.log").open("ab")
    subprocess.Popen(
        [sys.executable, str(SCRIPT)],
        stdout=out,
        stderr=err,
        cwd=str(ROOT),
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )


def write_status(data: dict) -> None:
    tmp = STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, STATUS)


def main() -> None:
    restart_count = 0
    while True:
        complete = COMPLETE_FLAG.exists()
        pid = is_running()
        if not complete and pid is None:
            restart_count += 1
            relaunch()
            time.sleep(5)
            pid = is_running()
        status = {
            "updated": time.strftime("%Y-%m-%d %H:%M:%S"),
            "complete": complete,
            "downloader_pid": pid,
            "restart_count": restart_count,
            "script": str(SCRIPT),
        }
        write_status(status)
        if complete:
            write_status({**status, "note": "downloader finished; supervisor exiting"})
            return
        time.sleep(POLL_SECONDS)


if __name__ == "__main__":
    main()
