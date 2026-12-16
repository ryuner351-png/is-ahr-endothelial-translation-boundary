#!/usr/bin/env python3
"""HC3 regression, Monte Carlo permutation and HKSJ sensitivity analyses."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
OUT = PROJECT / "results/statistical_sensitivity_v1"
OUT.mkdir(parents=True, exist_ok=True)


def perm_test(x, y, n_perm=100000, seed=20261216):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    observed = x.mean() - y.mean()
    combined = np.concatenate([x, y])
    nx, n = len(x), len(combined)
    rng = np.random.default_rng(seed)
    extreme = 0
    chunk = 5000
    for start in range(0, n_perm, chunk):
        size = min(chunk, n_perm - start)
        draws = np.array(
            [rng.choice(n, nx, replace=False) for _ in range(size)]
        )
        perm_x = combined[draws]
        totals = combined.sum()
        perm_diff = perm_x.mean(axis=1) - (
            (totals - perm_x.sum(axis=1)) / (n - nx)
        )
        extreme += int(np.sum(np.abs(perm_diff) >= abs(observed) - 1e-15))
    p = (extreme + 1) / (n_perm + 1)
    return {
        "observed_mean_difference": float(observed),
        "n_permutations": n_perm,
        "extreme_count": extreme,
        "permutation_p_two_sided": float(p),
    }


def fit_hc3(df, outcome, mask, case_labels):
    sub = df.loc[mask].copy()
    sub["y"] = (sub[outcome] - df[outcome].mean()) / df[outcome].std(ddof=1)
    sub["HF"] = sub["group"].isin(case_labels).astype(float)
    cols = ["HF"]
    if "age" in sub and sub["age"].notna().all():
        cols += ["age", "sex_male"]
    X = sm.add_constant(sub[cols].astype(float))
    fit = sm.OLS(sub["y"], X).fit(cov_type="HC3")
    ci = fit.conf_int().loc["HF"]
    return {
        "n": int(len(sub)),
        "beta_standardized_outcome": float(fit.params["HF"]),
        "HC3_se": float(fit.bse["HF"]),
        "HC3_t": float(fit.tvalues["HF"]),
        "HC3_p_two_sided": float(fit.pvalues["HF"]),
        "HC3_ci95": [float(ci.iloc[0]), float(ci.iloc[1])],
        "model": "z(outcome) ~ HF" + (" + age + sex_male" if len(cols) > 1 else ""),
    }


def hksj_meta(rows):
    yi = np.asarray([r["d"] for r in rows], float)
    ni1 = np.asarray([r["n_disease"] for r in rows], float)
    ni2 = np.asarray([r["n_control"] for r in rows], float)
    vi = (ni1 + ni2) / (ni1 * ni2) + yi**2 / (2 * (ni1 + ni2))
    wi = 1 / vi
    k = len(yi)
    fixed = np.sum(wi * yi) / np.sum(wi)
    q_fixed = np.sum(wi * (yi - fixed) ** 2)
    c = np.sum(wi) - np.sum(wi**2) / np.sum(wi)
    tau2 = max(0.0, (q_fixed - (k - 1)) / c) if c > 0 else 0.0
    wr = 1 / (vi + tau2)
    mu = np.sum(wr * yi) / np.sum(wr)
    q = np.sum(wr * (yi - mu) ** 2)
    var_hk = q / ((k - 1) * np.sum(wr)) if k > 1 else np.nan
    se_hk = math.sqrt(var_hk)
    crit = st.t.ppf(0.975, k - 1)
    p = 2 * st.t.sf(abs(mu / se_hk), k - 1)
    return {
        "k": k,
        "HKSJ_d": float(mu),
        "HKSJ_se": float(se_hk),
        "HKSJ_ci95": [float(mu - crit * se_hk), float(mu + crit * se_hk)],
        "HKSJ_p_two_sided": float(p),
        "Q": float(q),
        "tau2_DL": float(tau2),
        "t_critical_df1": float(crit),
    }


def main():
    dev = pd.read_csv(
        PROJECT / "results/m0_development_bulk_v1/development_sample_scores_v1.csv"
    )
    val = pd.read_csv(
        PROJECT
        / "results/dcm_ahr_suppression_validation_v1/validation_sample_scores_v1.csv"
    )
    outcomes = ["M0_AHR_core", "M1_endothelial_activation"]

    contrast_specs = [
        ("GSE116250", dev, "HF_vs_NF", {"NF"}, {"DCM", "ICM"}, 101),
        ("GSE57338", dev, "HF_vs_NF", {"NF"}, {"DCM", "ICM"}, 102),
        ("GSE55296", val, "DCM_vs_Control", {"Control"}, {"DCM"}, 103),
        ("GSE55296", val, "ICM_vs_Control", {"Control"}, {"ICM"}, 104),
        ("GSE55296", val, "DCM_vs_ICM", {"ICM"}, {"DCM"}, 105),
        ("GSE161472", val, "HFrEF_vs_NF", {"NF"}, {"HFrEF"}, 106),
    ]
    rows = []
    for cohort, frame, contrast, control_labels, case_labels, seed in contrast_specs:
        g = frame.loc[frame["cohort"] == cohort].copy()
        mask = g["group"].isin(control_labels | case_labels)
        for outcome in outcomes:
            case = g.loc[g["group"].isin(case_labels), outcome].to_numpy(float)
            ctrl = g.loc[g["group"].isin(control_labels), outcome].to_numpy(float)
            perm = perm_test(case, ctrl, n_perm=100000, seed=seed)
            hc3 = fit_hc3(g, outcome, mask, case_labels)
            rows.append(
                {
                    "cohort": cohort,
                    "contrast": contrast,
                    "outcome": outcome,
                    **perm,
                    **hc3,
                }
            )
    output = pd.DataFrame(rows)
    output.to_csv(OUT / "HC3_and_permutation_sensitivity.csv", index=False)

    # HKSJ for the two development cohorts' HF-vs-NF effects.
    dev_effects = pd.read_csv(
        PROJECT / "results/m0_development_bulk_v1/development_effect_sizes_v1.csv"
    )
    meta_rows = []
    for outcome in outcomes:
        recs = dev_effects.loc[
            (dev_effects["outcome"] == outcome)
            & (dev_effects["contrast"] == "HF_vs_NF")
        ]
        hksj_rows = [
            {
                "d": float(r["cohen_d"]),
                "n_disease": int(r["n_disease"]),
                "n_control": int(r["n_control"]),
            }
            for _, r in recs.iterrows()
        ]
        result = hksj_meta(hksj_rows)
        result["outcome"] = outcome
        meta_rows.append(result)
    meta = pd.DataFrame(meta_rows)
    meta.to_csv(OUT / "HKSJ_descriptive_meta_sensitivity.csv", index=False)

    summary = {
        "analysis_id": "POST_LOCK_STATISTICAL_SENSITIVITY_v1",
        "status": "technical sensitivity only; locked primary results remain unchanged",
        "methods": {
            "HC3": "heteroscedasticity-consistent ordinary least squares",
            "permutation": "100,000 Monte Carlo label permutations per two-group contrast",
            "meta_sensitivity": "Hartung-Knapp-Sidik-Jonkman with t(k-1) inference",
        },
        "HC3_all_contrasts": output[
            [
                "cohort", "contrast", "outcome", "n", "beta_standardized_outcome",
                "HC3_se", "HC3_t", "HC3_p_two_sided", "HC3_ci95", "model",
            ]
        ].to_dict(orient="records"),
        "HKSJ_development_HF": meta.to_dict(orient="records"),
        "interpretive_boundary": (
            "HC3, permutation and HKSJ checks assess numerical and small-sample "
            "robustness. They do not replace the locked effect sizes or create "
            "a new positive endpoint."
        ),
    }
    (OUT / "statistical_sensitivity_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(output.to_string(index=False))
    print(meta.to_string(index=False))


if __name__ == "__main__":
    main()
