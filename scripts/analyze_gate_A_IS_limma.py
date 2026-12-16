#!/usr/bin/env python3
"""Gate A-IS confirmation using the pure-Python InMoose port of limma."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

import analyze_gate_A_IS as welch
from inmoose_light.limma import eBayes, lmFit, topTable


MARKERS = ["CYP1A1", "CYP1B1", "AHRR", "F3"]


def collapse_frame(collapsed: dict[str, dict], titles: list[str]) -> pd.DataFrame:
    genes = list(collapsed)
    matrix = np.vstack([collapsed[g]["values"] for g in genes])
    return pd.DataFrame(matrix, index=genes, columns=titles)


def limma_table(frame: pd.DataFrame, titles: list[str]) -> pd.DataFrame:
    design = pd.DataFrame(
        {
            "Intercept": np.ones(len(titles), dtype=float),
            "IS_vs_KCl": [0.0] * 7 + [1.0] * 7,
        },
        index=titles,
    )
    fit = lmFit(frame, design=design)
    fit = eBayes(fit)
    table = topTable(
        fit,
        coef="column1",
        number=float("inf"),
        adjust_method="fdr_bh",
        sort_by="P",
    )
    table.index.name = "gene"
    return table.reset_index()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--series", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    series = Path(args.series)
    annotation = Path(args.annotation)
    outdir = Path(args.outdir)

    probe_map = welch.read_platform(annotation)
    titles, geos, values = welch.read_series_matrix(series)
    primary = welch.collapse(values, probe_map, "max_iqr")
    sensitivity = welch.collapse(values, probe_map, "median_iqr")
    result = limma_table(collapse_frame(primary, titles), titles)
    sens_result = limma_table(collapse_frame(sensitivity, titles), titles)

    result["direction"] = np.where(
        (result["log2FoldChange"] >= 0.5) & (result["adj_pvalue"] < 0.05),
        "up",
        np.where(
            (result["log2FoldChange"] <= -0.5) & (result["adj_pvalue"] < 0.05),
            "down",
            "ns",
        ),
    )
    result = result.sort_values(["adj_pvalue", "pvalue", "gene"]).reset_index(drop=True)
    sens_result["direction"] = np.where(
        (sens_result["log2FoldChange"] >= 0.5) & (sens_result["adj_pvalue"] < 0.05),
        "up",
        np.where(
            (sens_result["log2FoldChange"] <= -0.5) & (sens_result["adj_pvalue"] < 0.05),
            "down",
            "ns",
        ),
    )

    up = result[result["direction"] == "up"]
    down = result[result["direction"] == "down"]
    by_gene = {r["gene"]: r for r in result.to_dict("records")}
    markers = {}
    for marker in MARKERS:
        row = by_gene.get(marker)
        markers[marker] = (
            {
                "present": False,
                "expected_direction": "up",
            }
            if row is None
            else {
                "present": True,
                "expected_direction": "up",
                "log2FC": float(row["log2FoldChange"]),
                "limma_t": float(row["stat"]),
                "p_value": float(row["pvalue"]),
                "q_value": float(row["adj_pvalue"]),
                "direction_consistent": bool(row["log2FoldChange"] > 0),
            }
        )
    consistent_markers = sum(
        1 for m in markers.values() if m.get("direction_consistent", False)
    )

    sens_by = {r["gene"]: r for r in sens_result.to_dict("records")}
    primary_up = set(up["gene"])
    primary_down = set(down["gene"])
    up_same = sum(
        1 for g in primary_up if sens_by.get(g, {}).get("log2FoldChange", 0) > 0
    )
    down_same = sum(
        1 for g in primary_down if sens_by.get(g, {}).get("log2FoldChange", 0) < 0
    )
    up_frac = up_same / len(primary_up) if primary_up else 0.0
    down_frac = down_same / len(primary_down) if primary_down else 0.0

    requirements = {
        "up_at_least_20": len(up) >= 20,
        "down_at_least_20": len(down) >= 20,
        "markers_at_least_3_of_4": consistent_markers >= 3,
        "up_sensitivity_at_least_70pct": up_frac >= 0.70,
        "down_sensitivity_at_least_70pct": down_frac >= 0.70,
    }
    passed = all(requirements.values())
    summary = {
        "analysis_id": "gate_A_IS_limma_GSE34259_v1",
        "method": {
            "implementation": "InMoose 0.9.1 pure-Python limma port",
            "fit": "lmFit",
            "moderation": "eBayes(trend=False, robust=False)",
            "multiple_testing": "Benjamini-Hochberg",
            "effect_threshold": 0.5,
            "fdr_threshold": 0.05,
        },
        "input_hashes": {
            "series_matrix_sha256": welch.sha256(series),
            "annotation_sha256": welch.sha256(annotation),
        },
        "annotation": {
            "probes_series": len(values),
            "probes_unambiguous_gene": sum(1 for p in values if p in probe_map),
            "genes_after_collapse": len(primary),
            "primary_collapse": "max_iqr_across_all_samples",
            "sensitivity_collapse": "median_iqr_across_all_samples",
        },
        "counts": {
            "genes_tested": len(result),
            "up": len(up),
            "down": len(down),
            "significant_total": len(up) + len(down),
            "nominal_p_lt_0_05": int((result["pvalue"] < 0.05).sum()),
        },
        "canonical_markers": markers,
        "marker_direction_consistent": consistent_markers,
        "sensitivity_same_direction": {
            "up_same": up_same,
            "up_total": len(primary_up),
            "up_fraction": up_frac,
            "down_same": down_same,
            "down_total": len(primary_down),
            "down_fraction": down_frac,
        },
        "gate_A_IS": {
            "pass": bool(passed),
            "requirements": requirements,
            "decision": "PASS" if passed else "FAIL_UNDER_PRESPECIFIED_THRESHOLDS",
        },
    }

    outdir.mkdir(parents=True, exist_ok=True)
    result.to_csv(outdir / "gate_A_IS_limma_all_genes.csv", index=False)
    sens_result.to_csv(outdir / "gate_A_IS_limma_sensitivity_median_probe.csv", index=False)
    (outdir / "EUT_IS_up.txt").write_text(
        "\n".join(sorted(primary_up)) + "\n", encoding="utf-8"
    )
    (outdir / "EUT_IS_down.txt").write_text(
        "\n".join(sorted(primary_down)) + "\n", encoding="utf-8"
    )
    (outdir / "gate_A_IS_limma_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
