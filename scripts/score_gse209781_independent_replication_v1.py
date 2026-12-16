#!/usr/bin/env python3
"""Score frozen modules in sealed GSE209781 endothelial pseudobulks."""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.stats as st


PROJECT = Path(__file__).resolve().parents[1]
H5AD = (
    PROJECT
    / "results/GSE209781_independent_replication_v1/GSE209781_endothelial_cells_v1.h5ad"
)
OUTDIR = PROJECT / "results/GSE209781_independent_replication_v1"
GMT = PROJECT / "data/raw/MSigDB/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"

M0 = ["CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "F3"]
M1 = ["ICAM1", "SELE", "CCL2", "CXCL8", "IL6", "PTGS2"]
METABOLIC = [
    "SLC2A1", "HK2", "PFKFB3", "LDHA", "PGK1", "ENO1",
    "HIF1A", "VEGFA", "DDIT3", "ATF3", "HSPA5",
]
CONTENT = ["PECAM1", "VWF", "KDR", "EMCN", "CLDN5", "CDH5", "TEK", "FLT1"]


def read_gmt(path: Path, wanted: set[str]) -> dict[str, list[str]]:
    result = {}
    with path.open("rt", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[0] in wanted:
                result[parts[0]] = parts[2:]
    missing = sorted(wanted - set(result))
    if missing:
        raise RuntimeError(f"Missing MSigDB sets: {missing}")
    return result


def exact_direction_p(
    values: np.ndarray,
    groups: np.ndarray,
    expected: str | None,
) -> tuple[float | None, float]:
    values = np.asarray(values, dtype=float)
    groups = np.asarray(groups)
    n_disease = int((groups == "DKD").sum())
    observed = values[groups == "DKD"].mean() - values[groups == "control"].mean()
    directional = 0
    two_sided = 0
    total = 0
    for chosen in itertools.combinations(range(len(values)), n_disease):
        case_mask = np.zeros(len(values), dtype=bool)
        case_mask[list(chosen)] = True
        delta = values[case_mask].mean() - values[~case_mask].mean()
        total += 1
        if expected == "higher":
            directional += delta >= observed - 1e-12
        elif expected == "lower":
            directional += delta <= observed + 1e-12
        two_sided += abs(delta) >= abs(observed) - 1e-12
    p_dir = directional / total if expected else None
    return p_dir, two_sided / total


def effect_summary(
    scores: pd.DataFrame,
    module: str,
    expected: str | None,
) -> dict:
    control = scores.loc[scores["group"] == "control", module].to_numpy(float)
    disease = scores.loc[scores["group"] == "DKD", module].to_numpy(float)
    n1, n2 = len(control), len(disease)
    m1, m2 = control.mean(), disease.mean()
    s1, s2 = control.std(ddof=1), disease.std(ddof=1)
    df_pooled = n1 + n2 - 2
    pooled = math.sqrt(
        ((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / df_pooled
    )
    d = (m2 - m1) / pooled if pooled > 0 else float("nan")
    correction = 1 - 3 / (4 * (n1 + n2) - 9)
    g = d * correction
    se_welch = math.sqrt(s1**2 / n1 + s2**2 / n2)
    numerator = (s1**2 / n1 + s2**2 / n2) ** 2
    denominator = (s1**2 / n1) ** 2 / (n1 - 1) + (s2**2 / n2) ** 2 / (
        n2 - 1
    )
    df_welch = numerator / denominator if denominator > 0 else float("nan")
    tcrit = st.t.ppf(0.975, df_welch)
    welch_test = st.ttest_ind(disease, control, equal_var=False)
    p_dir, p_two = exact_direction_p(
        scores[module].to_numpy(float), scores["group"].to_numpy(), expected
    )
    return {
        "module": module,
        "expected_direction": expected,
        "n_control": n1,
        "n_dkd": n2,
        "control_mean": float(m1),
        "dkd_mean": float(m2),
        "mean_difference_dkd_minus_control": float(m2 - m1),
        "welch_ci95_low": float(m2 - m1 - tcrit * se_welch),
        "welch_ci95_high": float(m2 - m1 + tcrit * se_welch),
        "welch_df": float(df_welch),
        "welch_p_two_sided": float(welch_test.pvalue),
        "cohens_d": float(d),
        "hedges_g": float(g),
        "exact_directional_p": p_dir,
        "exact_two_sided_p": p_two,
        "direction_matches": (
            None
            if expected is None
            else (
                m2 > m1 if expected == "higher" else m2 < m1
            )
        ),
    }


def jsonable(value):
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, list):
        return [jsonable(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return None if not math.isfinite(float(value)) else float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def main() -> None:
    adata = ad.read_h5ad(H5AD)
    symbols = adata.var["gene_symbol"].astype(str).to_numpy()
    donors = sorted(adata.obs["sample_id"].unique())
    groups = {
        donor: ("DKD" if str(donor).startswith("DKD") else "control")
        for donor in donors
    }
    symbol_indices: dict[str, list[int]] = {}
    for index, symbol in enumerate(symbols):
        symbol_indices.setdefault(symbol, []).append(index)

    total_counts = []
    symbol_counts = np.zeros((len(donors), len(symbol_indices)), dtype=float)
    ordered_symbols = list(symbol_indices)
    for row, donor in enumerate(donors):
        matrix = adata[adata.obs["sample_id"] == donor].layers["counts"]
        gene_counts = np.asarray(matrix.sum(axis=0)).ravel().astype(float)
        total_counts.append(float(gene_counts.sum()))
        for col, symbol in enumerate(ordered_symbols):
            symbol_counts[row, col] = gene_counts[
                symbol_indices[symbol]
            ].sum()
    symbol_to_col = {symbol: i for i, symbol in enumerate(ordered_symbols)}
    cpm = symbol_counts / np.asarray(total_counts)[:, None] * 1e6
    log_cpm = np.log2(cpm + 1)

    hallmark = read_gmt(
        GMT,
        {
            "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
            "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
        },
    )
    excluded = set(M0 + M1)
    modules = {
        "M0_AHR_core": M0,
        "M1_endothelial_activation": M1,
        "metabolic_ER_stress_reprogramming": METABOLIC,
        "generic_inflammation": [
            g for g in hallmark["HALLMARK_TNFA_SIGNALING_VIA_NFKB"] if g not in excluded
        ],
        "generic_ECM_EMT": [
            g
            for g in hallmark["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
            if g not in excluded
        ],
        "endothelial_content_proxy": CONTENT,
    }
    score_frame = pd.DataFrame(
        {
            "donor_id": donors,
            "group": [groups[d] for d in donors],
            "endothelial_nuclei": [
                int((adata.obs["sample_id"] == donor).sum()) for donor in donors
            ],
            "pseudobulk_total_counts": total_counts,
        }
    )
    coverage = []
    for module, genes in modules.items():
        gene_zs = []
        for gene in genes:
            if gene not in symbol_to_col:
                coverage.append(
                    {
                        "module": module,
                        "gene": gene,
                        "status": "missing",
                        "value": None,
                    }
                )
                continue
            values = log_cpm[:, symbol_to_col[gene]]
            sd = values.std(ddof=1)
            if not np.isfinite(sd) or sd == 0:
                coverage.append(
                    {
                        "module": module,
                        "gene": gene,
                        "status": "constant",
                        "value": float(values[0]),
                    }
                )
                continue
            z = (values - values.mean()) / sd
            gene_zs.append(z)
            coverage.append(
                {
                    "module": module,
                    "gene": gene,
                    "status": "used",
                    "value": None,
                }
            )
        if not gene_zs:
            raise RuntimeError(f"No usable genes in module {module}")
        score_frame[module] = np.mean(np.vstack(gene_zs), axis=0)

    score_frame["paired_decoupling_activation_minus_AHR"] = (
        score_frame["M1_endothelial_activation"]
        - score_frame["M0_AHR_core"]
    )
    score_frame.to_csv(OUTDIR / "donor_endothelial_module_scores_v1.csv", index=False)
    pd.DataFrame(coverage).to_csv(
        OUTDIR / "module_gene_coverage_v1.csv", index=False
    )

    expectations = {
        "M0_AHR_core": "lower",
        "M1_endothelial_activation": "higher",
        "paired_decoupling_activation_minus_AHR": "higher",
        "metabolic_ER_stress_reprogramming": None,
        "generic_inflammation": None,
        "generic_ECM_EMT": None,
        "endothelial_content_proxy": None,
    }
    effects = [
        effect_summary(score_frame, module, expectation)
        for module, expectation in expectations.items()
    ]
    pd.DataFrame(effects).to_csv(
        OUTDIR / "donor_endothelial_module_effects_v1.csv", index=False
    )
    primary = effects[:3]
    m0, m1, paired = primary
    if (
        m0["hedges_g"] < 0
        and m1["hedges_g"] > 0
        and paired["hedges_g"] > 0
    ):
        interpretation = "two-axis replication"
    elif (
        (m0["hedges_g"] < 0) != (m1["hedges_g"] > 0)
    ):
        interpretation = "partial replication"
    else:
        interpretation = "failed replication"

    payload = {
        "analysis_id": "GSE209781_INDEPENDENT_ENDOTHELIAL_REPLICATION_v1",
        "unit": "donor endothelial pseudobulk",
        "n_donors": len(donors),
        "module_definition_source": "protocol/m0_m1_freeze_v1.json",
        "gene_standardization": "within cohort across six donors",
        "primary_interpretation": interpretation,
        "effects": effects,
        "coverage": coverage,
    }
    (OUTDIR / "independent_replication_results_v1.json").write_text(
        json.dumps(jsonable(payload), indent=2), encoding="utf-8"
    )

    lines = [
        "# GSE209781 独立 DKD 内皮复现结果",
        "",
        f"判定：**{interpretation}**。",
        "",
        "统计单位为 3 例 DKD 与 3 例对照的供体级内皮 pseudobulk。",
        "Hedges' g 为 DKD−control；95% CI 为原始均值差的 Welch 区间。",
        "方向性精确 P 由全部 20 种 3/3 标签置换计算。",
        "",
        "| 模块 | Hedges g | Δ Welch 95% CI | 方向性精确 P | 双侧 Welch P | 方向符合 |",
        "|---|---:|---:|---:|---:|---|",
    ]
    for row in effects:
        lines.append(
            "| {module} | {hedges_g:.3f} | [{welch_ci95_low:.3f}, "
            "{welch_ci95_high:.3f}] | {pdir} | {welch_p_two_sided:.4f} | "
            "{direction_matches} |".format(
                **row,
                pdir=(
                    "不适用"
                    if row["exact_directional_p"] is None
                    else f"{row['exact_directional_p']:.4f}"
                ),
            )
        )
    lines += [
        "",
        "边界：n=3/组，检验效能很低；精确方向性 P 的最小可达值为 0.05。",
        "该结果只表示第二个独立人肾单细胞队列中的方向性与效应量证据，不证明普遍性。",
        "所有模块、细胞标签、标准化和置换规则均在查看疾病模块分数前冻结。",
    ]
    (OUTDIR / "report_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(jsonable(payload["effects"]), indent=2), flush=True)
    print(f"interpretation={interpretation}", flush=True)


if __name__ == "__main__":
    main()
