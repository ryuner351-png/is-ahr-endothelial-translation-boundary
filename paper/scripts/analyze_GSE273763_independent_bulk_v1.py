#!/usr/bin/env python3
"""Frozen module scoring in the independent GSE273763 DKD bulk cohort."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
sys.path.insert(0, str(PROJECT / "scripts"))
from analyze_celltype_modules_v1 import cohen_d_ci  # noqa: E402


OUT = PROJECT / "results/GSE273763_independent_bulk_v1"
MODULES = OUT / "GSE273763_module_definitions.json"


def main():
    modules = json.loads(MODULES.read_text())
    expr = pd.read_csv(OUT / "GSE273763_target_voom_expression.csv", index_col=0)
    z = pd.DataFrame(index=expr.index, columns=expr.columns, dtype=float)
    constant = []
    for gene, row in expr.iterrows():
        sd = row.std(ddof=1)
        if not np.isfinite(sd) or sd <= 0:
            constant.append(gene)
        else:
            z.loc[gene] = (row - row.mean()) / sd
    scores = pd.DataFrame(index=expr.columns)
    availability = {}
    for module, genes in modules.items():
        available = [g for g in genes if g in z.index and z.loc[g].notna().all()]
        scores[module] = z.loc[available].mean(axis=0)
        availability[module] = {
            "prespecified": len(genes),
            "available": len(available),
            "unavailable": sorted(set(genes) - set(available)),
        }
    scores.index.name = "sample"
    scores = scores.reset_index()
    scores["group"] = np.where(
        scores["sample"].str.endswith("_DKD"), "DKD", "Donor"
    )
    scores.to_csv(OUT / "GSE273763_module_scores.csv", index=False)

    rows = []
    case = scores["group"] == "DKD"
    control = scores["group"] == "Donor"
    for module in modules:
        c = scores.loc[control, module].to_numpy(float)
        d = scores.loc[case, module].to_numpy(float)
        effect = cohen_d_ci(c, d)
        welch = st.ttest_ind(d, c, equal_var=False)
        rows.append(
            {
                "module": module,
                "n_DKD": len(d),
                "n_Donor": len(c),
                **effect,
                "welch_t": float(welch.statistic),
                "welch_p_two_sided": float(welch.pvalue),
            }
        )
    effects = pd.DataFrame(rows)
    effects.to_csv(OUT / "GSE273763_module_effects.csv", index=False)
    by = effects.set_index("module")
    two_axis = bool(
        by.loc["M0_AHR_core", "difference"] < 0
        and by.loc["M1_endothelial_activation", "difference"] > 0
    )
    three_axis = bool(
        two_axis
        and by.loc["metabolic_ER_stress_reprogramming", "difference"] < 0
    )
    result = {
        "analysis_id": "GSE273763_INDEPENDENT_KIDNEY_BULK_v1",
        "role": "independent tissue-level context; not endothelial-specific",
        "n_DKD": int(case.sum()),
        "n_Donor": int(control.sum()),
        "module_availability": availability,
        "constant_genes": constant,
        "effects": effects.to_dict(orient="records"),
        "two_axis_AHR_low_activation_high": two_axis,
        "three_axis_strict_pattern": three_axis,
    }
    (OUT / "GSE273763_results.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(effects.to_string(index=False))
    print("two-axis", two_axis, "three-axis", three_axis)


if __name__ == "__main__":
    main()
