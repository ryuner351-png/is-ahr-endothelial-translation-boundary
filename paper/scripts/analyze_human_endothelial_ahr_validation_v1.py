#!/usr/bin/env python3
"""Test selective AHR-activation rescue in independent human endothelial ligand data."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
sys.path.insert(0, str(PROJECT / "scripts"))
from analyze_celltype_modules_v1 import cohen_d_ci  # noqa: E402


OUT = PROJECT / "results/human_endothelial_ahr_validation_v1"


def standardized_effect(case, control):
    case = np.asarray(case, float)
    control = np.asarray(control, float)
    out = cohen_d_ci(control, case)
    welch = st.ttest_ind(case, control, equal_var=False)
    return {
        **out,
        "welch_t": float(welch.statistic),
        "welch_p_two_sided": float(welch.pvalue),
    }


def score_dataset(expr_symbol_by_sample: pd.DataFrame, modules):
    log_expr = np.log2(np.maximum(expr_symbol_by_sample.astype(float), 0) + 1)
    z = pd.DataFrame(index=log_expr.index, columns=log_expr.columns, dtype=float)
    constant = []
    for gene, row in log_expr.iterrows():
        sd = row.std(ddof=1)
        if not np.isfinite(sd) or sd <= 0:
            constant.append(gene)
        else:
            z.loc[gene] = (row - row.mean()) / sd
    scores = pd.DataFrame(index=log_expr.columns)
    details = {}
    for module, genes in modules.items():
        available = [g for g in genes if g in z.index and z.loc[g].notna().all()]
        scores[module] = z.loc[available].mean(axis=0)
        details[module] = {
            "prespecified": len(genes),
            "available": len(available),
            "unavailable": sorted(set(genes) - set(available)),
        }
    return scores, details, constant


def hc3_sex_adjusted(scores, metadata, outcome):
    y = scores[outcome].to_numpy(float)
    yz = (y - y.mean()) / y.std(ddof=1)
    # Use covariates from the score-index-aligned frame, not original metadata order.
    aligned = scores
    X = sm.add_constant(
        pd.DataFrame(
            {
                "ITE": aligned["ITE"].to_numpy(float),
                "sex_male": aligned["sex_male"].to_numpy(float),
            }
        )
    )
    fit = sm.OLS(yz, X).fit(cov_type="HC3")
    ci = fit.conf_int().loc["ITE"]
    return {
        "outcome": outcome,
        "n": int(len(y)),
        "ITE_beta_standardized_outcome": float(fit.params["ITE"]),
        "HC3_se": float(fit.bse["ITE"]),
        "HC3_t": float(fit.tvalues["ITE"]),
        "HC3_p": float(fit.pvalues["ITE"]),
        "HC3_ci95": [float(ci.iloc[0]), float(ci.iloc[1])],
        "model": "z(outcome) ~ ITE + sex_male (HC3)",
    }


def main():
    modules = json.loads((OUT / "module_definitions.json").read_text())
    # GSE250196 RSEM
    rsem = pd.read_csv(OUT / "GSE250196_target_RGEM_by_symbol.csv", index_col=0)
    meta250 = pd.read_csv(OUT / "GSE250196_metadata.csv")
    scores250, details250, const250 = score_dataset(rsem, modules)
    scores250 = scores250.join(meta250.set_index("sample_id"))
    scores250.insert(0, "cohort", "GSE250196")

    # GSE201780 voom
    voom = pd.read_csv(OUT / "GSE201780_target_voom_expression.csv", index_col=0)
    # voom expression is already log2-scale. Reuse score_dataset without an extra log.
    z = pd.DataFrame(index=voom.index, columns=voom.columns, dtype=float)
    constant780 = []
    for gene, row in voom.iterrows():
        sd = row.std(ddof=1)
        if not np.isfinite(sd) or sd <= 0:
            constant780.append(gene)
        else:
            z.loc[gene] = (row - row.mean()) / sd
    scores780 = pd.DataFrame(index=voom.columns)
    details780 = {}
    for module, genes in modules.items():
        available = [g for g in genes if g in z.index and z.loc[g].notna().all()]
        scores780[module] = z.loc[available].mean(axis=0)
        details780[module] = {
            "prespecified": len(genes),
            "available": len(available),
            "unavailable": sorted(set(genes) - set(available)),
        }
    meta780 = pd.read_csv(OUT / "GSE201780_metadata.csv")
    scores780 = scores780.join(meta780.set_index("sample_id"))
    scores780.insert(0, "cohort", "GSE201780")

    effects = []
    for cohort, scores, meta, indicator in [
        ("GSE250196", scores250, meta250, "ITE"),
        ("GSE201780", scores780, meta780, "FICZ"),
    ]:
        case_mask = meta[indicator].to_numpy() == 1
        ctrl_mask = meta[indicator].to_numpy() == 0
        for module in modules:
            e = standardized_effect(
                scores.loc[scores.index.isin(meta.loc[case_mask, "sample_id"]), module],
                scores.loc[scores.index.isin(meta.loc[ctrl_mask, "sample_id"]), module],
            )
            e.update(
                {
                    "cohort": cohort,
                    "treatment": indicator,
                    "module": module,
                    "n_treated": int(case_mask.sum()),
                    "n_control": int(ctrl_mask.sum()),
                }
            )
            effects.append(e)
    effects = pd.DataFrame(effects)
    effects.to_csv(OUT / "AHR_ligand_module_effects.csv", index=False)

    adj = [hc3_sex_adjusted(scores250, meta250, outcome) for outcome in modules]
    adj = pd.DataFrame(adj)
    adj.to_csv(OUT / "GSE250196_sex_adjusted_HC3.csv", index=False)

    pivot = effects.pivot(index="module", columns="cohort", values="difference")
    selective = {}
    for module in modules:
        selective[module] = {
            "GSE250196": float(pivot.loc[module, "GSE250196"]),
            "GSE201780": float(pivot.loc[module, "GSE201780"]),
        }
    pass_hypothesis = bool(
        selective["M0_AHR_core"]["GSE250196"] > 0
        and selective["M0_AHR_core"]["GSE201780"] > 0
        and selective["M1_endothelial_activation"]["GSE250196"] < 0
        and selective["M1_endothelial_activation"]["GSE201780"] < 0
    )
    controls_not_both_up = bool(
        not (
            selective["generic_inflammation"]["GSE250196"] > 0
            and selective["generic_inflammation"]["GSE201780"] > 0
        )
        or not (
            selective["generic_ECM_EMT"]["GSE250196"] > 0
            and selective["generic_ECM_EMT"]["GSE201780"] > 0
        )
    )
    result = {
        "analysis_id": "HUMAN_ENDOTHELIAL_AHR_ACTIVATION_VALIDATION_v1",
        "hypothesis": "AHR ligand increases M0 and decreases M1 in both human endothelial datasets",
        "module_availability": {
            "GSE250196": details250,
            "GSE201780": details780,
        },
        "effects": effects.to_dict(orient="records"),
        "GSE250196_sex_adjusted_HC3": adj.to_dict(orient="records"),
        "direction_summary": selective,
        "selective_M0_up_M1_down_in_both": pass_hypothesis,
        "controls_not_consistently_up_both": controls_not_both_up,
        "overall_selective_rescue_pass": bool(pass_hypothesis and controls_not_both_up),
        "interpretation_rule": (
            "AHR ligand may upregulate M0 without selective M1 suppression. "
            "Failure rejects the stronger therapeutic-rescue interpretation, not acute AhR induction."
        ),
    }
    (OUT / "human_endothelial_ahr_validation_results.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    pd.concat([scores250, scores780], ignore_index=True).to_csv(
        OUT / "human_endothelial_ahr_sample_scores.csv", index=False
    )
    print(
        effects[
            effects["module"].isin(["M0_AHR_core", "M1_endothelial_activation"])
        ][
            [
                "cohort", "treatment", "module", "difference",
                "cohen_d", "cohen_d_ci95", "welch_p_two_sided",
            ]
        ].to_string(index=False)
    )
    print("Selective M0-up/M1-down in both:", pass_hypothesis)
    print("Overall selective rescue pass:", result["overall_selective_rescue_pass"])


if __name__ == "__main__":
    main()
