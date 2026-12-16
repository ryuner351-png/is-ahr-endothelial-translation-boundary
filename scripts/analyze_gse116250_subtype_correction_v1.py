#!/usr/bin/env python3
"""Recompute GSE116250 DCM/ICM M0 effects from frozen donor scores."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st


PROJECT = Path(__file__).resolve().parents[1]
SCORES = (
    PROJECT
    / "results/m0_development_bulk_v1/development_sample_scores_v1.csv"
)
OUT = PROJECT / "results/gse116250_subtype_correction_v1"
SEED = 20261216


def cohen_d_ci(control: np.ndarray, disease: np.ndarray) -> dict:
    n1, n2 = len(control), len(disease)
    m1, m2 = control.mean(), disease.mean()
    s1, s2 = control.std(ddof=1), disease.std(ddof=1)
    df = n1 + n2 - 2
    pooled = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / df)
    d = (m2 - m1) / pooled
    rng = np.random.default_rng(SEED)
    boot = []
    for _ in range(10000):
        bc = rng.choice(control, size=n1, replace=True)
        bd = rng.choice(disease, size=n2, replace=True)
        bp = math.sqrt(
            ((n1 - 1) * np.var(bc, ddof=1) + (n2 - 1) * np.var(bd, ddof=1))
            / df
        )
        if bp > 0:
            boot.append((bd.mean() - bc.mean()) / bp)
    ci = np.percentile(boot, [2.5, 97.5])
    return {
        "difference_disease_minus_control": float(m2 - m1),
        "cohen_d": float(d),
        "cohen_d_ci95_low": float(ci[0]),
        "cohen_d_ci95_high": float(ci[1]),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    data = pd.read_csv(SCORES)
    data = data.loc[data["cohort"].eq("GSE116250")]
    control = data.loc[data["group"].eq("NF"), "M0_AHR_core"].to_numpy(float)
    rows = []
    for group in ("DCM", "ICM"):
        disease = data.loc[
            data["group"].eq(group), "M0_AHR_core"
        ].to_numpy(float)
        result = cohen_d_ci(control, disease)
        test = st.ttest_ind(disease, control, equal_var=False)
        rows.append(
            {
                "cohort": "GSE116250",
                "outcome": "M0_AHR_core",
                "contrast": f"{group}_vs_NF",
                "n_disease": len(disease),
                "n_control": len(control),
                "welch_p_two_sided": float(test.pvalue),
                **result,
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "GSE116250_subtype_effects_v1.csv", index=False)
    payload = {
        "analysis_id": "GSE116250_SUBTYPE_CORRECTION_v1",
        "reason": "Recompute subtype effects directly from frozen donor scores; historical gate summary contained GSE57338 values under a GSE116250 label.",
        "input": str(SCORES.relative_to(PROJECT)),
        "seed": SEED,
        "results": rows,
    }
    (OUT / "results_v1.json").write_text(
        json.dumps(payload, indent=2), encoding="utf-8"
    )
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
