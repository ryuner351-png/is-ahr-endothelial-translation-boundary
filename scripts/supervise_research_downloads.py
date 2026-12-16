#!/usr/bin/env python3
"""Keep the two remaining downloaders alive until their completion flags exist."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
LOGS = ROOT / "logs"
SCRIPTS = ROOT / "scripts"
SUPERVISOR_STATUS = LOGS / "download_supervisor_status.json"

TARGETS = [
    (
        "gse183852",
        SCRIPTS / "download_gse183852_parallel.py",
        LOGS / "download_gse183852_complete.flag",
    ),
    (
        "tmao_sra",
        SCRIPTS / "download_tmao_sra.py",
        LOGS / "download_tmao_sra_complete.flag",
    ),
]


def process_running(script_name: str) -> bool:
    command = (
        "Get-CimInstance Win32_Process -Filter \"Name='python.exe'\" | "
        f"Where-Object {{$_.CommandLine -like '*{script_name}*'}} | "
        "Select-Object -First 1 -ExpandProperty ProcessId"
    )
    result = subprocess.run(
        ["powershell", "-NoProfile", "-Command", command],
        capture_output=True,
        text=True,
    )
    return bool(result.stdout.strip())


def launch(name: str, script: Path) -> None:
    out = (LOGS / f"download_{name}_stdout.log").open("ab")
    err = (LOGS / f"download_{name}_stderr.log").open("ab")
    subprocess.Popen(
        [sys.executable, str(script)],
        stdout=out,
        stderr=err,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )


def write_status(data: dict) -> None:
    tmp = SUPERVISOR_STATUS.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, SUPERVISOR_STATUS)


def main() -> None:
    while True:
        status = {}
        all_complete = True
        for name, script, flag in TARGETS:
            complete = flag.exists()
            running = process_running(script.name)
            if not complete and not running:
                launch(name, script)
                time.sleep(2)
                running = process_running(script.name)
            status[name] = {
                "complete": complete,
                "running": running,
                "script": str(script),
                "updated": time.strftime("%Y-%m-%d %H:%M:%S"),
            }
            all_complete = all_complete and complete
        write_status(status)
        if all_complete:
            (LOGS / "download_supervisor_complete.flag").write_text("complete\n", encoding="utf-8")
            return
        time.sleep(30)


if __name__ == "__main__":
    main()
