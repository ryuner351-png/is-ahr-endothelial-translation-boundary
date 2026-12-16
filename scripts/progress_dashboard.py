#!/usr/bin/env python3
"""Generate a self-refreshing local HTML download progress dashboard."""

from __future__ import annotations

import html
import json
import os
import subprocess
import time
from pathlib import Path


ROOT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RAW = ROOT / "data" / "raw"
PARTS = ROOT / "data" / "download_parts_tmao_sra"
LOG = ROOT / "logs" / "serial_download.log"
HTML = ROOT / "progress_dashboard.html"
STATE = ROOT / "logs" / "dashboard_speed_state.json"

TARGETS = {
    "SRR22085519_1": 4134720121,
    "SRR22085519_2": 4217012756,
    "SRR22085520_1": 3957109945,
    "SRR22085520_2": 3953747720,
    "SRR22085521_1": 3991610017,
    "SRR22085521_2": 4038984679,
    "SRR22085522_1": 3968013435,
    "SRR22085522_2": 3992174581,
    "SRR22085523_1": 4055645415,
    "SRR22085523_2": 4035960854,
    "SRR22085524_1": 3992811012,
    "SRR22085524_2": 4099045321,
}


def gb(value: int) -> str:
    return f"{value / 1_000_000_000:.2f} GB"


def css_bar(pct: float, color: str = "#0f766e") -> str:
    pct = max(0.0, min(100.0, pct))
    return (
        f'<div class="bar"><div class="fill" style="width:{pct:.2f}%;'
        f'background:{color}"></div></div>'
    )


def active_processes() -> tuple[bool, int]:
    command = (
        "Get-CimInstance Win32_Process | Where-Object {"
        "$_.Name -eq 'python.exe' -and $_.CommandLine -match "
        "'serial_research_downloader\\.py'} | Select-Object -ExpandProperty ProcessId"
    )
    result = subprocess.run(
        ["powershell", "-NoProfile", "-Command", command],
        capture_output=True,
        text=True,
    )
    task_running = bool(result.stdout.strip())
    curl = subprocess.run(
        ["tasklist", "/FI", "IMAGENAME eq curl.exe", "/FO", "CSV", "/NH"],
        capture_output=True,
        text=True,
        errors="ignore",
    ).stdout
    curl_count = sum(1 for line in curl.splitlines() if '"curl.exe"' in line.lower())
    return task_running, curl_count


def read_rows() -> tuple[list[dict], Path | None]:
    rows = []
    active = None
    latest = 0.0
    for key, total in TARGETS.items():
        final = RAW / "GSE216833" / "SRA" / f"{key}.fastq.gz"
        if final.exists() and final.stat().st_size == total:
            rows.append({"key": key, "bytes": total, "total": total, "status": "complete", "pct": 100.0})
            continue
        directory = PARTS / key
        completed = 0
        live = 0
        mtime = 0.0
        if directory.exists():
            for path in directory.iterdir():
                if not path.is_file():
                    continue
                if path.name.startswith("part") and not path.name.endswith((".tmp", ".md5")):
                    completed += path.stat().st_size
                    mtime = max(mtime, path.stat().st_mtime)
                elif path.name.startswith("part") and path.name.endswith(".tmp"):
                    live += path.stat().st_size
                    mtime = max(mtime, path.stat().st_mtime)
        actual = min(total, completed + live)
        status = "downloading" if live or completed else "waiting"
        if mtime > latest and actual:
            latest = mtime
            active = final
        rows.append(
            {
                "key": key,
                "bytes": actual,
                "total": total,
                "status": status,
                "pct": actual / total * 100,
            }
        )
    return rows, active


def main() -> None:
    last_bytes = 0
    last_time = time.time()
    while True:
        rows, active = read_rows()
        total = sum(row["total"] for row in rows)
        current = sum(row["bytes"] for row in rows)
        completed = sum(row["status"] == "complete" for row in rows)
        now = time.time()
        elapsed = max(0.1, now - last_time)
        speed = max(0.0, (current - last_bytes) / elapsed)
        last_bytes, last_time = current, now
        remaining = total - current
        eta = remaining / speed if speed > 100_000 else None
        task_running, curl_count = active_processes()
        log_lines = LOG.read_text(encoding="utf-8", errors="ignore").splitlines()[-10:] if LOG.exists() else []
        log_html = "<br>".join(html.escape(line) for line in reversed(log_lines))
        progress = current / total * 100 if total else 0
        current_file = active.name.replace(".fastq.gz", "") if active else "等待／校验中"
        eta_text = (
            f"{int(eta // 3600)}小时 {int((eta % 3600) // 60)}分钟"
            if eta is not None
            else "计算中"
        )

        table_rows = []
        for row in rows:
            color = "#16a34a" if row["status"] == "complete" else ("#0ea5e9" if row["status"] == "downloading" else "#94a3b8")
            status_text = {"complete": "已完成", "downloading": "下载中", "waiting": "等待"}[row["status"]]
            table_rows.append(
                f"<tr><td>{row['key']}</td><td>{css_bar(row['pct'], color)}</td>"
                f"<td>{row['pct']:.1f}%</td><td>{gb(row['bytes'])} / {gb(row['total'])}</td>"
                f"<td><span class='pill' style='background:{color}'>{status_text}</span></td></tr>"
            )

        document = f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta http-equiv="refresh" content="5">
<title>本研究数据库下载进度</title>
<style>
body{{margin:0;background:#edf2f7;color:#172033;font-family:"Microsoft YaHei",Arial,sans-serif}}
.wrap{{max-width:1180px;margin:28px auto;padding:0 22px 40px}}
h1{{margin:0 0 8px;font-size:30px}} .sub{{color:#64748b;margin-bottom:22px}}
.card{{background:white;border-radius:16px;padding:22px;margin-bottom:18px;box-shadow:0 8px 28px rgba(15,23,42,.08)}}
.big{{font-size:46px;font-weight:800;color:#0f766e}} .hero{{display:flex;align-items:center;gap:28px}}
.bar{{height:14px;background:#e2e8f0;border-radius:20px;overflow:hidden;min-width:180px}}
.fill{{height:100%;border-radius:20px;transition:width .5s}} .overall{{height:22px}}
.stats{{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:18px}}
.stat{{background:#f8fafc;border-radius:12px;padding:14px}} .label{{font-size:13px;color:#64748b}}
.value{{font-size:20px;font-weight:700;margin-top:6px}}
table{{width:100%;border-collapse:collapse}} th,td{{padding:12px 10px;border-bottom:1px solid #e2e8f0;text-align:left}}
th{{font-size:13px;color:#64748b}} .pill{{color:white;border-radius:999px;padding:4px 10px;font-size:12px}}
.log{{background:#0f172a;color:#cbd5e1;border-radius:12px;padding:16px;font:13px/1.7 Consolas,monospace;max-height:260px;overflow:hidden}}
.running{{color:#15803d;font-weight:700}} .stopped{{color:#b91c1c;font-weight:700}}
</style></head><body><div class="wrap">
<h1>本研究数据库下载进度</h1><div class="sub">每5秒自动刷新 · 更新时间 {time.strftime('%Y-%m-%d %H:%M:%S')}</div>
<div class="card"><div class="hero"><div class="big">{progress:.1f}%</div><div style="flex:1">
<div>{css_bar(progress, '#0f766e').replace('height:14px', 'height:22px')}</div>
<div style="margin-top:8px;color:#475569">GSE216833 原始 FASTQ：{gb(current)} / {gb(total)}</div></div></div>
<div class="stats">
<div class="stat"><div class="label">任务状态</div><div class="value {'running' if task_running else 'stopped'}">{'运行中' if task_running else '已停止'}</div></div>
<div class="stat"><div class="label">当前文件</div><div class="value">{html.escape(current_file)}</div></div>
<div class="stat"><div class="label">实时速度</div><div class="value">{speed/1_000_000:.2f} MB/s</div></div>
<div class="stat"><div class="label">预计剩余</div><div class="value">{eta_text}</div></div>
</div>
<div class="stats">
<div class="stat"><div class="label">已完成 FASTQ</div><div class="value">{completed} / 12</div></div>
<div class="stat"><div class="label">活跃连接</div><div class="value">{curl_count}</div></div>
<div class="stat"><div class="label">GSE183852</div><div class="value">4 / 4 已完成</div></div>
<div class="stat"><div class="label">CELLxGENE</div><div class="value">H5AD + fragment 已完成</div></div>
</div></div>
<div class="card"><h2>GSE216833 FASTQ 文件进度</h2><table><thead><tr><th>文件</th><th>进度</th><th>百分比</th><th>大小</th><th>状态</th></tr></thead>
<tbody>{''.join(table_rows)}</tbody></table></div>
<div class="card"><h2>最近日志</h2><div class="log">{log_html}</div></div>
</div></body></html>"""
        tmp = HTML.with_suffix(".tmp")
        tmp.write_text(document, encoding="utf-8")
        os.replace(tmp, HTML)
        STATE.write_text(json.dumps({"current": current, "time": now, "speed": speed}), encoding="utf-8")
        time.sleep(5)


if __name__ == "__main__":
    main()
