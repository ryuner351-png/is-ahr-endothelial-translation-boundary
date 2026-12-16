#!/usr/bin/env python3
"""Gate A-IS analysis for GSE34259.

This is a reproducible, probe-blind gene collapsing and differential-expression
script. It uses ordinary Welch t tests with BH FDR as a provisional analysis;
the protocol's final confirmation should be rerun in limma.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import statistics
from pathlib import Path

import numpy as np
from scipy import stats


MARKERS = ["CYP1A1", "CYP1B1", "AHRR", "F3"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_platform(path: Path) -> dict[str, list[str]]:
    mapping: dict[str, list[str]] = {}
    in_table = False
    header: list[str] | None = None
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line == "!platform_table_begin":
                in_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_table:
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
                continue
            if len(fields) <= 2:
                continue
            probe = fields[0].strip()
            symbol = fields[2].strip() if len(fields) > 2 else ""
            if not probe or not symbol or symbol in {"---", "NA", "N/A"}:
                continue
            # Exclude ambiguous multi-gene annotations from the primary mapping.
            if "///" in symbol or ";" in symbol or "," in symbol:
                continue
            mapping.setdefault(probe, [])
            if symbol not in mapping[probe]:
                mapping[probe].append(symbol)
    return {p: s for p, s in mapping.items() if len(s) == 1}


def read_series_matrix(path: Path) -> tuple[list[str], list[str], dict[str, np.ndarray]]:
    sample_titles: list[str] = []
    geos: list[str] = []
    values: dict[str, np.ndarray] = {}
    in_table = False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith("!Sample_title"):
                sample_titles = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                geos = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith('"ID_REF"'):
                table_header = [x.strip('"') for x in line.split("\t")]
                assert table_header[1:] == geos
                in_table = True
                continue
            elif in_table:
                if line.startswith("!"):
                    break
                fields = line.split("\t")
                if len(fields) != len(geos) + 1:
                    continue
                probe = fields[0].strip('"')
                try:
                    arr = np.asarray([float(x) for x in fields[1:]], dtype=float)
                except ValueError:
                    continue
                if np.all(np.isfinite(arr)):
                    values[probe] = arr
    if not sample_titles or not geos or not values:
        raise RuntimeError("Failed to parse GSE34259 series matrix")
    return sample_titles, geos, values


def qvalues(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p values."""
    pvals = np.asarray(pvals, dtype=float)
    n = pvals.size
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = ranked * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.minimum(adj, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = adj
    return out


def collapse(
    values: dict[str, np.ndarray],
    probe_map: dict[str, list[str]],
    method: str,
) -> dict[str, dict]:
    candidates: dict[str, list[tuple[float, str, np.ndarray]]] = {}
    for probe, arr in values.items():
        symbols = probe_map.get(probe)
        if not symbols:
            continue
        symbol = symbols[0]
        q75, q25 = np.percentile(arr, [75, 25])
        iqr = float(q75 - q25)
        candidates.setdefault(symbol, []).append((iqr, probe, arr))

    collapsed: dict[str, dict] = {}
    for symbol, entries in candidates.items():
        entries.sort(key=lambda x: (x[0], x[1]))
        if method == "max_iqr":
            chosen = entries[-1]
        elif method == "median_iqr":
            chosen = entries[len(entries) // 2]
        else:
            raise ValueError(method)
        collapsed[symbol] = {
            "probe": chosen[1],
            "iqr": chosen[0],
            "values": chosen[2],
            "n_probes": len(entries),
        }
    return collapsed


def differential(
    collapsed: dict[str, dict],
    sample_titles: list[str],
) -> list[dict]:
    is_idx = [i for i, title in enumerate(sample_titles) if title.startswith("IS ")]
    ctl_idx = [i for i, title in enumerate(sample_titles) if title.startswith("KCl ")]
    if len(is_idx) != 7 or len(ctl_idx) != 7:
        raise RuntimeError(f"Unexpected group sizes: IS={len(is_idx)}, KCl={len(ctl_idx)}")

    rows: list[dict] = []
    for gene, rec in collapsed.items():
        arr = rec["values"]
        case = arr[is_idx]
        ctrl = arr[ctl_idx]
        diff = float(np.mean(case) - np.mean(ctrl))
        t_stat, p_val = stats.ttest_ind(case, ctrl, equal_var=False)
        rows.append(
            {
                "gene": gene,
                "probe": rec["probe"],
                "n_probes": rec["n_probes"],
                "probe_iqr_all": rec["iqr"],
                "mean_KCl": float(np.mean(ctrl)),
                "mean_IS": float(np.mean(case)),
                "log2FC_IS_vs_KCl": diff,
                "welch_t": float(t_stat) if np.isfinite(t_stat) else 0.0,
                "p_value": float(p_val) if np.isfinite(p_val) else 1.0,
            }
        )

    q = qvalues(np.asarray([r["p_value"] for r in rows]))
    for r, qq in zip(rows, q):
        r["q_value"] = float(qq)
        if r["log2FC_IS_vs_KCl"] >= 0.5 and r["q_value"] < 0.05:
            r["direction"] = "up"
        elif r["log2FC_IS_vs_KCl"] <= -0.5 and r["q_value"] < 0.05:
            r["direction"] = "down"
        else:
            r["direction"] = "ns"
    rows.sort(key=lambda r: (r["q_value"], -abs(r["log2FC_IS_vs_KCl"]), r["gene"]))
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def marker_summary(rows: list[dict]) -> dict[str, dict]:
    by_gene = {r["gene"]: r for r in rows}
    out: dict[str, dict] = {}
    for marker in MARKERS:
        if marker not in by_gene:
            out[marker] = {"present": False, "expected_direction": "up"}
            continue
        r = by_gene[marker]
        out[marker] = {
            "present": True,
            "expected_direction": "up",
            "log2FC": r["log2FC_IS_vs_KCl"],
            "Welch_t": r["welch_t"],
            "p_value": r["p_value"],
            "q_value": r["q_value"],
            "direction_consistent": bool(r["log2FC_IS_vs_KCl"] > 0),
        }
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--series", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    series = Path(args.series)
    annotation = Path(args.annotation)
    outdir = Path(args.outdir)

    probe_map = read_platform(annotation)
    titles, geos, values = read_series_matrix(series)
    primary = collapse(values, probe_map, "max_iqr")
    sensitivity = collapse(values, probe_map, "median_iqr")
    rows = differential(primary, titles)
    sens_rows = differential(sensitivity, titles)

    up = [r for r in rows if r["direction"] == "up"]
    down = [r for r in rows if r["direction"] == "down"]
    markers = marker_summary(rows)
    consistent_markers = sum(
        1 for v in markers.values() if v.get("direction_consistent", False)
    )

    primary_up = {r["gene"] for r in up}
    primary_down = {r["gene"] for r in down}
    sens_by = {r["gene"]: r for r in sens_rows}
    up_same = sum(
        1 for g in primary_up if g in sens_by and sens_by[g]["log2FC_IS_vs_KCl"] > 0
    )
    down_same = sum(
        1 for g in primary_down if g in sens_by and sens_by[g]["log2FC_IS_vs_KCl"] < 0
    )
    up_pct = (up_same / len(primary_up)) if primary_up else 0
    down_pct = (down_same / len(primary_down)) if primary_down else 0

    gate_pass = (
        len(up) >= 20
        and len(down) >= 20
        and consistent_markers >= 3
        and up_pct >= 0.70
        and down_pct >= 0.70
    )

    summary = {
        "analysis_id": "gate_A_IS_GSE34259_v1",
        "series": "GSE34259",
        "platform": "GPL6480",
        "input_hashes": {
            "series_matrix_sha256": sha256(series),
            "annotation_sha256": sha256(annotation),
        },
        "samples": {"total": len(titles), "IS": 7, "KCl": 7},
        "annotation": {
            "probes_series": len(values),
            "probes_unambiguous_gene": sum(1 for p in values if p in probe_map),
            "genes_after_collapse": len(primary),
            "collapse_primary": "max_iqr_across_all_samples",
            "collapse_sensitivity": "median_iqr_across_all_samples",
        },
        "differential_method": {
            "test": "Welch two-sample t test",
            "multiple_testing": "Benjamini-Hochberg",
            "effect_threshold": 0.5,
            "fdr_threshold": 0.05,
            "status": "PROVISIONAL_PENDING_LIMMA_CONFIRMATION",
        },
        "counts": {
            "genes_tested": len(rows),
            "up": len(up),
            "down": len(down),
            "significant_total": len(up) + len(down),
        },
        "canonical_markers": markers,
        "marker_direction_consistent": consistent_markers,
        "sensitivity_overlap_same_direction": {
            "up_same": up_same,
            "up_total": len(primary_up),
            "up_fraction": up_pct,
            "down_same": down_same,
            "down_total": len(primary_down),
            "down_fraction": down_pct,
        },
        "gate_A_IS": {
            "provisional_pass": bool(gate_pass),
            "requirements": {
                "up_at_least_20": len(up) >= 20,
                "down_at_least_20": len(down) >= 20,
                "markers_at_least_3_of_4": consistent_markers >= 3,
                "up_sensitivity_at_least_70pct": up_pct >= 0.70,
                "down_sensitivity_at_least_70pct": down_pct >= 0.70,
            },
            "interpretation": (
                "Provisional Welch/BH gate result; rerun in limma before final lock."
            ),
        },
    }

    outdir.mkdir(parents=True, exist_ok=True)
    write_csv(outdir / "gate_A_IS_all_genes.csv", rows)
    write_csv(outdir / "gate_A_IS_sensitivity_median_probe.csv", sens_rows)
    (outdir / "EUT_IS_up.txt").write_text("\n".join(sorted(primary_up)) + "\n", encoding="utf-8")
    (outdir / "EUT_IS_down.txt").write_text("\n".join(sorted(primary_down)) + "\n", encoding="utf-8")
    (outdir / "gate_A_IS_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
