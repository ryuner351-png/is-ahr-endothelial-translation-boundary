#!/usr/bin/env python3
"""Generate manuscript figures from locked/exploratory result tables."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
OUT = PROJECT / "paper/figures"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    }
)


def save(fig, name):
    fig.savefig(OUT / name, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def figure1():
    fig, ax = plt.subplots(figsize=(8.2, 6.0))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    boxes = [
        (8, 80, 36, 13, "#DCE9F5", "GSE34259 raw Agilent scans\n7 IS vs 7 KCl HUVEC"),
        (56, 80, 36, 13, "#DCE9F5", "Perturbation-only module freeze\nM0: AHR core | M1: activation"),
        (8, 56, 36, 13, "#E8F1DD", "Heart development cohorts\nGSE116250 + GSE57338"),
        (56, 56, 36, 13, "#F8E1E1", "Gate 2: positive-HF hypothesis\nfailed (M0 d < 0)"),
        (8, 32, 36, 13, "#FFF1CC", "Post-development hypothesis\nDCM-specific AHR suppression"),
        (56, 32, 36, 13, "#F8E1E1", "Locked validation failed\nGSE55296 + GSE161472"),
        (8, 8, 36, 13, "#E7E1F5", "Kidney endothelial snRNA\nGSE195460 donor pseudobulk"),
        (56, 8, 36, 13, "#E7E1F5", "Submodule decoupling only\nno support for causality"),
    ]
    for x, y, w, h, color, text in boxes:
        patch = FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.5,rounding_size=2",
            linewidth=1.1,
            edgecolor="#333333",
            facecolor=color,
        )
        ax.add_patch(patch)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=9.2)

    arrows = [
        ((44, 86.5), (56, 86.5)),
        ((26, 80), (26, 69)),
        ((44, 62.5), (56, 62.5)),
        ((74, 56), (74, 45)),
        ((56, 38.5), (44, 38.5)),
        ((26, 32), (26, 21)),
        ((44, 14.5), (56, 14.5)),
        ((74, 32), (74, 21)),
    ]
    for start, end in arrows:
        ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=12,
                linewidth=1.1,
                color="#444444",
            )
        )
    ax.text(
        50,
        98,
        "Protocol-locked analysis flow and failure boundaries",
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold",
    )
    save(fig, "Figure1_study_flow.png")


def figure2():
    df = pd.read_csv(
        PROJECT
        / "results/gse34259_raw_agilent_v1/GSE34259_canonical_marker_results.csv"
    )
    df = df.loc[
        df["present"].eq(True)
        & df["module"].isin(["AHR_core", "endothelial_activation"])
    ].copy()
    order = (
        df.groupby("module", sort=False)["log2FC"]
        .mean()
        .sort_values()
        .index.tolist()
    )
    df["module_order"] = df["module"].map({m: i for i, m in enumerate(order)})
    df = df.sort_values(["module_order", "log2FC"]).reset_index(drop=True)
    y = np.arange(len(df))
    colors = df["module"].map(
        {"AHR_core": "#3366AA", "endothelial_activation": "#C85245"}
    )
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    ax.hlines(y, 0, df["log2FC"], color=colors, alpha=0.45, linewidth=1.5)
    ax.scatter(
        df["log2FC"],
        y,
        color=colors,
        s=48,
        label="Quantile-normalized primary",
        zorder=3,
    )
    ax.scatter(
        df["no_quantile_log2FC"],
        y,
        facecolors="white",
        edgecolors="#333333",
        marker="D",
        s=28,
        label="No-quantile sensitivity",
        zorder=4,
    )
    ax.axvline(0, color="#333333", linewidth=0.8)
    ax.axvline(0.5, color="#999999", linestyle="--", linewidth=0.8)
    ax.set_yticks(y, df["gene"])
    ax.set_xlabel("IS vs KCl log2 fold change")
    ax.set_title("Perturbation support for the frozen M0 and M1 genes")
    ax.legend(frameon=False, loc="lower right")
    save(fig, "Figure2_perturbation_modules.png")


def forest(ax, rows, title):
    y = np.arange(len(rows))
    colors = [
        "#2C7A6B" if r["label"].startswith("M0") else "#C68B2C" for r in rows
    ]
    vals = [r["d"] for r in rows]
    lo = [r["d"] - r["lo"] for r in rows]
    hi = [r["hi"] - r["d"] for r in rows]
    ax.errorbar(
        vals,
        y,
        xerr=np.vstack([lo, hi]),
        fmt="o",
        color="none",
        ecolor="#555555",
        elinewidth=1.2,
        capsize=2.5,
        markersize=0,
    )
    ax.scatter(vals, y, c=colors, s=42, zorder=3)
    ax.axvline(0, color="#333333", linewidth=0.9)
    ax.set_yticks(y, [r["label"] for r in rows])
    ax.invert_yaxis()
    ax.set_xlabel("Cohen's d (HF minus control)")
    ax.set_title(title)


def figure3():
    dev = pd.read_csv(
        PROJECT / "results/m0_development_bulk_v1/development_effect_sizes_v1.csv"
    )
    val = pd.read_csv(
        PROJECT
        / "results/dcm_ahr_suppression_validation_v1/validation_effect_sizes_v1.csv"
    )
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.8), gridspec_kw={"width_ratios": [1, 1.25]})
    dev_rows = []
    for cohort, short in [("GSE116250", "GSE116250"), ("GSE57338", "GSE57338")]:
        for outcome, label in [
            ("M0_AHR_core", "M0 AHR"),
            ("M1_endothelial_activation", "M1 activation"),
        ]:
            r = dev.loc[
                (dev["cohort"] == cohort)
                & (dev["contrast"] == "HF_vs_NF")
                & (dev["outcome"] == outcome)
            ].iloc[0]
            dev_rows.append(
                {
                    "label": f"{label} | {short}",
                    "d": r["cohen_d"],
                    "lo": r["cohen_d_ci95"][0],
                    "hi": r["cohen_d_ci95"][1],
                }
            )
    forest(axes[0], dev_rows, "A  Heart-failure development")

    val_rows = []
    for cohort, contrast, short, prefix in [
        ("GSE55296", "DCM_vs_Control", "DCM vs control", "M0"),
        ("GSE55296", "ICM_vs_Control", "ICM vs control", "M0"),
        ("GSE55296", "DCM_vs_ICM", "DCM vs ICM", "M0"),
        ("GSE161472", "HFrEF_vs_NF", "HFrEF vs NF", "M0"),
    ]:
        r = val.loc[
            (val["cohort"] == cohort)
            & (val["contrast"] == contrast)
            & (val["outcome"] == "M0_AHR_core")
        ].iloc[0]
        val_rows.append(
            {
                "label": f"M0 | {short}",
                "d": r["cohen_d"],
                "lo": r["cohen_d_ci95"][0],
                "hi": r["cohen_d_ci95"][1],
            }
        )
    forest(axes[1], val_rows, "B  Independent validation")
    fig.subplots_adjust(wspace=0.8)
    save(fig, "Figure3_heart_effects.png")


def figure4():
    sn = pd.read_csv(
        PROJECT / "results/module_decoupling_v1/snrna_component_effects_v1.csv"
    )
    endo = sn.loc[sn["lineage"].eq("Endothelial")].copy()
    order_map = {
        "A_AHR_core": "AHR core",
        "A_endothelial_activation": "Activation",
        "A_metabolic_ER_stress_reprogramming": "Metabolic/ER",
        "Module_A": "Composite A",
        "generic_inflammation": "Generic inflammation",
        "generic_ECM_EMT": "Generic ECM/EMT",
    }
    endo = endo.loc[endo["outcome"].isin(order_map)].copy()
    endo["label"] = endo["outcome"].map(order_map)
    endo = endo.set_index("outcome").loc[list(order_map)].reset_index()

    bulk = pd.read_csv(
        PROJECT / "results/module_decoupling_v1/bulk_effect_sizes_v1.csv"
    )
    keep_contexts = {
        "GSE30528_glomerulus_GPL571": "GSE30528 glom",
        "GSE104948_glomerulus_GPL22945": "GSE104948 glom 1",
        "GSE104948_glomerulus_GPL24120": "GSE104948 glom 2",
        "GSE142025_whole_kidney": "GSE142025 advanced",
    }
    sub = bulk.loc[
        bulk["context_id"].isin(keep_contexts)
        & bulk["case_label"].isin(["DKD", "Advanced_DKD"])
        & bulk["outcome"].isin(
            ["AHR_core", "endothelial_activation", "metabolic_ER_stress_reprogramming"]
        )
    ].copy()
    sub["context_label"] = sub["context_id"].map(keep_contexts)
    sub["module_label"] = sub["outcome"].map(
        {
            "AHR_core": "AHR",
            "endothelial_activation": "ACT",
            "metabolic_ER_stress_reprogramming": "MET",
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(9.3, 4.9), gridspec_kw={"width_ratios": [1, 1.3]})
    rows = [
        {
            "label": r["label"],
            "d": r["cohen_d"],
            "lo": r["cohen_d_ci95"][0],
            "hi": r["cohen_d_ci95"][1],
        }
        for _, r in endo.iterrows()
    ]
    forest(axes[0], rows, "A  GSE195460 endothelial nuclei")

    order = ["AHR", "ACT", "MET"]
    colors = {"AHR": "#3366AA", "ACT": "#C85245", "MET": "#5B9A68"}
    ylabs = []
    ypositions = []
    y = 0
    for ctx in keep_contexts.values():
        for mod in order:
            r = sub.loc[
                (sub["context_label"] == ctx) & (sub["module_label"] == mod)
            ].iloc[0]
            axes[1].errorbar(
                r["cohen_d"],
                y,
                xerr=np.array(
                    [
                        [r["cohen_d"] - r["cohen_d_ci95"][0]],
                        [r["cohen_d_ci95"][1] - r["cohen_d"]],
                    ]
                ),
                fmt="o",
                color=colors[mod],
                ecolor="#666666",
                capsize=2.2,
                markersize=5,
            )
            ypositions.append(y)
            ylabs.append(f"{ctx} | {mod}")
            y += 1
        y += 1
    axes[1].axvline(0, color="#333333", linewidth=0.9)
    axes[1].set_yticks(ypositions, ylabs)
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Cohen's d (DKD minus control)")
    axes[1].set_title("B  External kidney tissue contexts")
    fig.subplots_adjust(wspace=0.8)
    save(fig, "Figure4_kidney_submodules.png")


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
    figure4()
    print("Generated 4 figures in", OUT)
