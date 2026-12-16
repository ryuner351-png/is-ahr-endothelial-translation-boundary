#!/usr/bin/env python3
"""Select an IS program filter using perturbation-data stability only.

No Bulk disease outcome is read by this script. Candidate filters are compared
by stratified 7-fold leave-one-replicate-per-group stability of limma moderated
t rankings.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import analyze_gate_A_IS as base
from inmoose_light.limma import eBayes, lmFit


MARKERS = ["CYP1A1", "CYP1B1", "AHRR", "F3"]


def fit_limma(frame: pd.DataFrame, titles: list[str], keep_idx: list[int] | None = None) -> pd.DataFrame:
    if keep_idx is None:
        keep_idx = list(range(len(titles)))
    kept_titles = [titles[i] for i in keep_idx]
    case = [i for i, t in enumerate(kept_titles) if t.startswith("IS ")]
    ctrl = [i for i, t in enumerate(kept_titles) if t.startswith("KCl ")]
    if len(case) == 0 or len(ctrl) == 0:
        raise RuntimeError("Empty case/control group")
    design = pd.DataFrame(
        {
            "Intercept": np.ones(len(kept_titles), dtype=float),
            "IS_vs_KCl": [1.0 if t.startswith("IS ") else 0.0 for t in kept_titles],
        },
        index=kept_titles,
    )
    fit = lmFit(frame.iloc[:, keep_idx], design=design)
    fit = eBayes(fit)
    # Read coefficients and moderated effects directly to avoid topTable's
    # dependency on column naming and sorting.
    return pd.DataFrame(
        {
            "log2FoldChange": np.asarray(fit.coefficients)[:, 1],
            "moderated_t": np.asarray(fit.t)[:, 1],
            "p_value": np.asarray(fit.p_value)[:, 1],
        },
        index=frame.index,
    )


def top_tail_jaccard(a: pd.Series, b: pd.Series, frac: float = 0.05) -> float:
    n = max(1, int(round(len(a) * frac)))
    top_a = set(a.sort_values(ascending=False).head(n).index)
    top_b = set(b.sort_values(ascending=False).head(n).index)
    bot_a = set(a.sort_values().head(n).index)
    bot_b = set(b.sort_values().head(n).index)
    def jac(x: set, y: set) -> float:
        return len(x & y) / len(x | y)
    return (jac(top_a, top_b) + jac(bot_a, bot_b)) / 2.0


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--series", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    series = Path(args.series)
    annotation = Path(args.annotation)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    probe_map = base.read_platform(annotation)
    titles, geos, values = base.read_series_matrix(series)
    collapsed = base.collapse(values, probe_map, "max_iqr")
    genes = list(collapsed)
    matrix = np.vstack([collapsed[g]["values"] for g in genes])
    frame_all = pd.DataFrame(matrix, index=genes, columns=titles)
    expr_mean = frame_all.mean(axis=1)
    expr_iqr = pd.Series(
        [collapsed[g]["iqr"] for g in genes],
        index=genes,
    )
    q_mean_25, q_mean_50 = expr_mean.quantile([0.25, 0.50])
    q_iqr_25 = expr_iqr.quantile([0.25])[0.25]

    candidates = {
        "all_genes": pd.Series(True, index=genes),
        "mean_ge_q25": expr_mean >= q_mean_25,
        "mean_ge_q50": expr_mean >= q_mean_50,
        "mean_ge_q25_and_iqr_ge_q25": (expr_mean >= q_mean_25) & (expr_iqr >= q_iqr_25),
        "mean_ge_q50_and_iqr_ge_q50": (expr_mean >= q_mean_50) & (expr_iqr >= expr_iqr.quantile(0.5)),
    }
    min_genes = int(np.ceil(0.50 * len(genes)))
    is_indices = [i for i, t in enumerate(titles) if t.startswith("IS ")]
    ctl_indices = [i for i, t in enumerate(titles) if t.startswith("KCl ")]

    summary_rows = []
    for name, mask_series in candidates.items():
        mask_genes = list(mask_series[mask_series].index)
        n_genes = len(mask_genes)
        markers_present = {m: m in set(mask_genes) for m in MARKERS}
        eligible_size = n_genes >= min_genes
        full_frame = frame_all.loc[mask_genes]
        full = fit_limma(full_frame, titles)
        marker_signs = {
            m: bool(full.loc[m, "moderated_t"] > 0) if m in full.index else False
            for m in MARKERS
        }
        marker_ok = all(marker_signs.values())

        rhos, jacs = [], []
        # Seven balanced folds: one IS and one KCl replicate removed per fold.
        for k in range(7):
            remove = {is_indices[k], ctl_indices[k]}
            keep = [i for i in range(len(titles)) if i not in remove]
            loo = fit_limma(full_frame, titles, keep_idx=keep)
            rho = stats.spearmanr(
                full["moderated_t"].loc[loo.index].to_numpy(),
                loo["moderated_t"].to_numpy(),
            ).statistic
            rhos.append(float(rho))
            jacs.append(top_tail_jaccard(full["moderated_t"], loo["moderated_t"]))

        summary_rows.append(
            {
                "filter": name,
                "n_genes": n_genes,
                "eligible_size": eligible_size,
                "markers_all_present": all(markers_present.values()),
                "marker_signs_positive": marker_signs,
                "marker_ok": marker_ok,
                "mean_loo_spearman": float(np.mean(rhos)),
                "sd_loo_spearman": float(np.std(rhos, ddof=1)),
                "mean_tail5pct_jaccard": float(np.mean(jacs)),
                "sd_tail5pct_jaccard": float(np.std(jacs, ddof=1)),
                "n_up_fdr05_fc05": int(
                    ((full["log2FoldChange"] >= 0.5) & (full["p_value"] < np.nan)).sum()
                ),
            }
        )

    eligible = [
        r for r in summary_rows if r["eligible_size"] and r["marker_ok"]
    ]
    if not eligible:
        raise RuntimeError("No eligible filter retained markers and minimum gene count")
    eligible.sort(
        key=lambda r: (
            r["mean_loo_spearman"],
            r["mean_tail5pct_jaccard"],
            r["n_genes"],
        ),
        reverse=True,
    )
    selected = eligible[0]["filter"]

    # Remove the placeholder diagnostic field; FDR is calculated on the final v2 fit.
    for r in summary_rows:
        r.pop("n_up_fdr05_fc05", None)
    final_mask = candidates[selected]
    final_genes = list(final_mask[final_mask].index)
    final = fit_limma(frame_all.loc[final_genes], titles)
    final = final.sort_values(["moderated_t", "log2FoldChange"], ascending=[True, True])
    final["rank"] = np.arange(1, len(final) + 1)
    final["weight"] = np.linspace(-1.0, 1.0, len(final))
    final.index.name = "gene"

    result = {
        "program_version": "EUT-IS-v2",
        "selection_principle": "GSE34259 perturbation data only; no Bulk outcome used",
        "candidate_results": summary_rows,
        "eligibility_rules": {
            "minimum_genes": min_genes,
            "all_four_markers_retained": True,
            "all_four_markers_positive": True,
        },
        "selected_filter": selected,
        "selected_n_genes": len(final_genes),
        "selected_summary": next(r for r in summary_rows if r["filter"] == selected),
        "status": "FROZEN_FOR_LOCKED_VALIDATION",
    }
    final.to_csv(outdir / "EUT_IS_v2_rank_weights.csv")
    (outdir / "filter_selection_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
