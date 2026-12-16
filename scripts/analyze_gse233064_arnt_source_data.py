#!/usr/bin/env python3
"""Quantify published human endothelial ARNT perturbation source data."""

from __future__ import annotations

import csv
import itertools
import json
import math
import statistics
from pathlib import Path

import openpyxl


ROOT = Path(__file__).resolve().parents[1]
WORKBOOK = ROOT / "data/raw/GSE233064/42003_2025_7753_MOESM4_ESM.xlsx"
OUTDIR = ROOT / "results/GSE233064_arnt_source_data_v1"


ANALYSES = [
    {
        "id": "fig7c_arnt_mrna",
        "figure": "7C",
        "cell": "HCMVEC",
        "assay": "qPCR",
        "gene": "ARNT",
        "condition": "siARNT vs scramble",
        "comparison": "siARNT - scramble",
        "expected": "lower",
        "control": ("Figure 7", "B14:B16"),
        "perturbed": ("Figure 7", "C14:C16"),
    },
    {
        "id": "fig7b_il6_protein",
        "figure": "7B",
        "cell": "HCMVEC",
        "assay": "IL6 immunofluorescence intensity",
        "gene": "IL6",
        "condition": "siARNT vs scramble",
        "comparison": "siARNT - scramble",
        "expected": "higher",
        "control": ("Figure 7", "B3:B8"),
        "perturbed": ("Figure 7", "C3:C10"),
    },
    {
        "id": "fig7d_icam1_mrna",
        "figure": "7D",
        "cell": "HCMVEC",
        "assay": "qPCR",
        "gene": "ICAM1",
        "condition": "siARNT vs scramble",
        "comparison": "siARNT - scramble",
        "expected": "higher",
        "control": ("Figure 7", "C19:G19"),
        "perturbed": ("Figure 7", "H19:L19"),
    },
    {
        "id": "fig7d_vcam1_mrna",
        "figure": "7D",
        "cell": "HCMVEC",
        "assay": "qPCR",
        "gene": "VCAM1",
        "condition": "siARNT vs scramble",
        "comparison": "siARNT - scramble",
        "expected": "higher",
        "control": ("Figure 7", "C20:G20"),
        "perturbed": ("Figure 7", "H20:L20"),
    },
    {
        "id": "fig7d_tnf_mrna",
        "figure": "7D",
        "cell": "HCMVEC",
        "assay": "qPCR",
        "gene": "TNF",
        "condition": "siARNT vs scramble",
        "comparison": "siARNT - scramble",
        "expected": "higher",
        "control": ("Figure 7", "C21:G21"),
        "perturbed": ("Figure 7", "H21:L21"),
    },
    {
        "id": "fig8b_il6_mrna_rescue",
        "figure": "8B",
        "cell": "HAEC",
        "assay": "qPCR",
        "gene": "IL6",
        "condition": "ARNT overexpression after HIF2A siRNA",
        "comparison": "siHIF2A+ARNT-OE - siHIF2A",
        "expected": "lower",
        "control": ("Figure 8", "C3:C5"),
        "perturbed": ("Figure 8", "D3:D5"),
    },
    {
        "id": "fig8b_icam1_mrna_rescue",
        "figure": "8B",
        "cell": "HAEC",
        "assay": "qPCR",
        "gene": "ICAM1",
        "condition": "ARNT overexpression after HIF2A siRNA",
        "comparison": "siHIF2A+ARNT-OE - siHIF2A",
        "expected": "lower",
        "control": ("Figure 8", "C9:C11"),
        "perturbed": ("Figure 8", "D9:D12"),
    },
    {
        "id": "fig8b_vcam1_mrna_rescue",
        "figure": "8B",
        "cell": "HAEC",
        "assay": "qPCR",
        "gene": "VCAM1",
        "condition": "ARNT overexpression after HIF2A siRNA",
        "comparison": "siHIF2A+ARNT-OE - siHIF2A",
        "expected": "lower",
        "control": ("Figure 8", "C15:C17"),
        "perturbed": ("Figure 8", "D15:D20"),
    },
    {
        "id": "fig8b_tnf_mrna_rescue",
        "figure": "8B",
        "cell": "HAEC",
        "assay": "qPCR",
        "gene": "TNF",
        "condition": "ARNT overexpression after HIF2A siRNA",
        "comparison": "siHIF2A+ARNT-OE - siHIF2A",
        "expected": "lower",
        "control": ("Figure 8", "C24:C26"),
        "perturbed": ("Figure 8", "D24:D26"),
    },
]


def welch_ci(a: list[float], b: list[float]) -> tuple[float, float]:
    # Normal approximation is used only for a compact descriptive interval.
    diff = statistics.mean(b) - statistics.mean(a)
    va = statistics.variance(a) / len(a)
    vb = statistics.variance(b) / len(b)
    se = math.sqrt(va + vb)
    return diff - 1.96 * se, diff + 1.96 * se


def hedges_g(a: list[float], b: list[float]) -> float:
    n1, n2 = len(a), len(b)
    pooled = math.sqrt(
        ((n1 - 1) * statistics.variance(a) + (n2 - 1) * statistics.variance(b))
        / (n1 + n2 - 2)
    )
    if pooled == 0:
        return math.nan
    correction = 1 - 3 / (4 * (n1 + n2) - 9)
    return (statistics.mean(b) - statistics.mean(a)) / pooled * correction


def exact_permutation(
    a: list[float], b: list[float], expected: str
) -> tuple[float, float]:
    combined = a + b
    n_b = len(b)
    observed = statistics.mean(b) - statistics.mean(a)
    directional_extreme = 0
    two_sided = 0
    total = 0
    for indices in itertools.combinations(range(len(combined)), n_b):
        chosen = set(indices)
        group_b = [combined[i] for i in indices]
        group_a = [combined[i] for i in range(len(combined)) if i not in chosen]
        delta = statistics.mean(group_b) - statistics.mean(group_a)
        total += 1
        if expected == "higher":
            directional_extreme += delta >= observed - 1e-12
        else:
            directional_extreme += delta <= observed + 1e-12
        two_sided += abs(delta) >= abs(observed) - 1e-12
    return directional_extreme / total, two_sided / total


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    workbook = openpyxl.load_workbook(WORKBOOK, read_only=True, data_only=True)
    rows = []
    for item in ANALYSES:
        control_sheet, control_range = item["control"]
        perturbed_sheet, perturbed_range = item["perturbed"]
        a = [
            float(cell.value)
            for row in workbook[control_sheet][control_range]
            for cell in row
            if cell.value is not None
        ]
        b = [
            float(cell.value)
            for row in workbook[perturbed_sheet][perturbed_range]
            for cell in row
            if cell.value is not None
        ]
        low, high = welch_ci(a, b)
        directional_p, two_sided_p = exact_permutation(a, b, item["expected"])
        rows.append(
            {
                "id": item["id"],
                "figure": item["figure"],
                "cell": item["cell"],
                "assay": item["assay"],
                "gene": item["gene"],
                "condition": item["condition"],
                "comparison": item["comparison"],
                "expected": item["expected"],
                "n_reference": len(a),
                "n_perturbed": len(b),
                "mean_reference": statistics.mean(a),
                "sd_reference": statistics.stdev(a),
                "mean_perturbed": statistics.mean(b),
                "sd_perturbed": statistics.stdev(b),
                "mean_difference": statistics.mean(b) - statistics.mean(a),
                "normal_95ci_low": low,
                "normal_95ci_high": high,
                "hedges_g": hedges_g(a, b),
                "exact_directional_p": directional_p,
                "exact_two_sided_p": two_sided_p,
                "direction_matches_source_text": (
                    statistics.mean(b) < statistics.mean(a)
                    if item["expected"] == "lower"
                    else statistics.mean(b) > statistics.mean(a)
                ),
            }
        )

    csv_path = OUTDIR / "source_data_effects_v1.csv"
    with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "analysis_id": "GSE233064_ARNT_HUMAN_ENDOTHELIAL_SOURCE_DATA_v1",
        "status": "retrospective analysis of published source-data workbook; not preregistered",
        "workbook": str(WORKBOOK.relative_to(ROOT)),
        "article": "PMID 40089572; DOI 10.1038/s42003-025-07753-1",
        "scope": "direct human endothelial ARNT perturbation; targeted qPCR and IL6 immunofluorescence, not whole transcriptome",
        "results": rows,
    }
    (OUTDIR / "results_v1.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    lines = [
        "# GSE233064 人内皮 ARNT 直接扰动源数据定量核查",
        "",
        "来源：Communications Biology 2025，PMID 40089572；Supplementary Data 1。",
        "",
        "该分析是对已发表源数据的回顾性定量核查，不是预注册的全转录组分析。",
        "它提供直接的人内皮 ARNT 双向扰动与炎症标志物证据，但不能替代 ARNT 扰动 RNA-seq。",
        "",
        "| 图 | 细胞 | 检测 | 比较 | n | Hedges g | 方向性精确 P | 方向符合 |",
        "|---|---|---|---|---:|---:|---:|---|",
    ]
    for row in rows:
        lines.append(
            "| {figure} | {cell} | {gene} ({assay}) | {comparison} | "
            "{n_reference}/{n_perturbed} | {hedges_g:.3f} | "
            "{exact_directional_p:.4f} | {direction_matches_source_text} |".format(**row)
        )
    lines += [
        "",
        "解释边界：`ICAM1` 和 `IL6` 属于冻结 M1 基因，但该数据只覆盖 M1 的少数组分，",
        "不能据此声称完整 M1 模块已在 ARNT 扰动中被复现。Figure 8B 的 ARNT 过表达",
        "发生在 HIF2A siRNA 背景中，因此它验证的是该背景下的救援效应。",
    ]
    (OUTDIR / "report_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
