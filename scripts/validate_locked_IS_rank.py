#!/usr/bin/env python3
"""Locked Bulk validation of the frozen EUT-IS-v2 continuous rank program."""

from __future__ import annotations

import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

import analyze_gate_A_IS as base


def bh(pvals: list[float]) -> list[float]:
    a = np.asarray(pvals, dtype=float)
    order = np.argsort(a)
    ranked = a[order]
    q = ranked * len(a) / np.arange(1, len(a) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out.tolist()


def effect(score: np.ndarray, mask_a: np.ndarray, mask_b: np.ndarray) -> dict:
    a, b = score[mask_a], score[mask_b]
    na, nb = len(a), len(b)
    ma, mb = float(a.mean()), float(b.mean())
    va, vb = float(a.var(ddof=1)), float(b.var(ddof=1))
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    d = (ma - mb) / sp if sp > 0 else 0.0
    t, p = stats.ttest_ind(a, b, equal_var=False)
    se_d = math.sqrt((na + nb) / (na * nb) + d * d / (2 * (na + nb)))
    return {
        "n_a": int(na),
        "n_b": int(nb),
        "mean_a": ma,
        "mean_b": mb,
        "difference": ma - mb,
        "cohens_d": d,
        "d_se": se_d,
        "welch_t": float(t),
        "welch_p": float(p),
    }


def random_null(
    z: np.ndarray,
    weights: np.ndarray,
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    n_perm: int,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    out: list[float] = []
    chunk = 50
    na, nb = len(idx_a), len(idx_b)
    for start in range(0, n_perm, chunk):
        size = min(chunk, n_perm - start)
        w = np.empty((len(weights), size), dtype=float)
        for j in range(size):
            w[:, j] = rng.permutation(weights)
        scores = z.T @ w / np.abs(w).sum(axis=0)
        a, b = scores[idx_a, :], scores[idx_b, :]
        ma, mb = a.mean(axis=0), b.mean(axis=0)
        va, vb = a.var(axis=0, ddof=1), b.var(axis=0, ddof=1)
        sp = np.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
        out.extend(((ma - mb) / sp).tolist())
    return np.asarray(out)


def parse_metadata(series: Path, dataset: str) -> pd.DataFrame:
    rows: dict[str, list[str]] = {}
    titles: list[str] = []
    with gzip.open(series, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                if vals:
                    key = vals[0].split(":", 1)[0].strip()
                    rows[key] = vals
            elif line.startswith('"ID_REF"'):
                break
    out = pd.DataFrame({"title": titles})
    if dataset == "GSE30528":
        out["group"] = ["DKD" if t.startswith("Diabetic") else "Control" for t in titles]
    else:
        statuses = [x.split(":", 1)[1].strip() for x in rows.get("disease status", [])]
        out["disease_status"] = statuses
        out["group"] = [
            "NF"
            if s.lower().startswith("non-failing")
            else ("DCM" if "dilated" in s.lower() else "ICM")
            for s in statuses
        ]
        if "age" in rows:
            out["age"] = [float(x.split(":", 1)[1]) for x in rows["age"]]
        if "gender" in rows:
            out["sex"] = [x.split(":", 1)[1].strip() for x in rows["gender"]]
    return out


def load_platform_dataset(
    series: Path,
    annotation: Path,
    weights: pd.Series,
) -> tuple[np.ndarray, list[str], dict]:
    probe_map = base.read_platform(annotation)
    titles, geos, values = base.read_series_matrix(series)
    collapsed = base.collapse(values, probe_map, "max_iqr")
    program_genes = sorted(g for g in collapsed if g in weights.index)
    matrix = np.vstack([collapsed[g]["values"] for g in program_genes])
    mu = matrix.mean(axis=1, keepdims=True)
    sd = matrix.std(axis=1, ddof=1, keepdims=True)
    z = np.divide(matrix - mu, sd, out=np.zeros_like(matrix), where=sd > 0)
    w = weights.loc[program_genes].to_numpy(dtype=float)
    score = (z * w[:, None]).sum(axis=0) / np.abs(w).sum()
    info = {
        "probes_series": len(values),
        "probes_unambiguous_gene": sum(1 for p in values if p in probe_map),
        "genes_after_collapse": len(collapsed),
        "genes_with_frozen_weight": len(program_genes),
        "groups": len(titles),
        "z": z,
        "weights": w,
        "score": score,
        "sample_ids": titles,
    }
    return info


def meta_random_effects(effects: list[dict]) -> dict:
    yi = np.asarray([e["cohens_d"] for e in effects])
    vi = np.asarray([e["d_se"] ** 2 for e in effects])
    wi = 1.0 / vi
    fixed = (wi * yi).sum() / wi.sum()
    q = (wi * (yi - fixed) ** 2).sum()
    df = len(yi) - 1
    c = wi.sum() - (wi ** 2).sum() / wi.sum()
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    wr = 1.0 / (vi + tau2)
    mu = (wr * yi).sum() / wr.sum()
    se = math.sqrt(1.0 / wr.sum())
    i2 = max(0.0, (q - df) / q * 100.0) if q > 0 else 0.0
    return {
        "random_effect_d": float(mu),
        "se": se,
        "ci95": [float(mu - 1.96 * se), float(mu + 1.96 * se)],
        "Q": float(q),
        "I2_percent": float(i2),
        "tau2": float(tau2),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--program", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--permutations", type=int, default=10000)
    ap.add_argument("--gse30528-series", required=True)
    ap.add_argument("--gpl571", required=True)
    ap.add_argument("--gse57338-series", required=True)
    ap.add_argument("--gpl11532", required=True)
    args = ap.parse_args()

    weights_df = pd.read_csv(args.program)
    weights = weights_df.set_index("gene")["weight"].astype(float)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    k_info = load_platform_dataset(Path(args.gse30528_series), Path(args.gpl571), weights)
    h_info = load_platform_dataset(Path(args.gse57338_series), Path(args.gpl11532), weights)
    k_meta = parse_metadata(Path(args.gse30528_series), "GSE30528")
    h_meta = parse_metadata(Path(args.gse57338_series), "GSE57338")
    if len(k_meta) != len(k_info["score"]) or len(h_meta) != len(h_info["score"]):
        raise RuntimeError("Metadata and expression sample counts differ")

    k_mask = k_meta["group"].to_numpy()
    k_eff = effect(k_info["score"], k_mask == "DKD", k_mask == "Control")
    h_mask = h_meta["group"].to_numpy()
    h_hf = np.isin(h_mask, ["DCM", "ICM"])
    h_nf = h_mask == "NF"
    h_eff = effect(h_info["score"], h_hf, h_nf)
    h_dcm = effect(h_info["score"], h_mask == "DCM", h_nf)
    h_icm = effect(h_info["score"], h_mask == "ICM", h_nf)

    # Primary multiple-testing correction over the two locked disease contrasts.
    q_welch = bh([k_eff["welch_p"], h_eff["welch_p"]])
    k_eff["q_welch_primary"] = q_welch[0]
    h_eff["q_welch_primary"] = q_welch[1]

    k_null = random_null(
        k_info["z"],
        k_info["weights"],
        np.where(k_mask == "DKD")[0],
        np.where(k_mask == "Control")[0],
        args.permutations,
        20261216,
    )
    h_null = random_null(
        h_info["z"],
        h_info["weights"],
        np.where(h_hf)[0],
        np.where(h_nf)[0],
        args.permutations,
        20261217,
    )
    k_p = (1 + int((k_null >= k_eff["cohens_d"]).sum())) / (args.permutations + 1)
    h_p = (1 + int((h_null >= h_eff["cohens_d"]).sum())) / (args.permutations + 1)
    q_emp = bh([k_p, h_p])
    k_eff["random_empirical_p_positive"] = k_p
    k_eff["q_random_primary"] = q_emp[0]
    h_eff["random_empirical_p_positive"] = h_p
    h_eff["q_random_primary"] = q_emp[1]

    meta = meta_random_effects([k_eff, h_eff])
    criteria = {
        "same_positive_direction": k_eff["cohens_d"] > 0 and h_eff["cohens_d"] > 0,
        "kidney_d_at_least_0_20": k_eff["cohens_d"] >= 0.20,
        "heart_d_at_least_0_20": h_eff["cohens_d"] >= 0.20,
        "kidney_q_welch_lt_0_05": k_eff["q_welch_primary"] < 0.05,
        "heart_q_welch_lt_0_05": h_eff["q_welch_primary"] < 0.05,
        "kidney_q_random_lt_0_05": k_eff["q_random_primary"] < 0.05,
        "heart_q_random_lt_0_05": h_eff["q_random_primary"] < 0.05,
        "meta_d_at_least_0_20": meta["random_effect_d"] >= 0.20,
        "meta_ci_excludes_zero": meta["ci95"][0] > 0,
        "heterogeneity_I2_le_50": meta["I2_percent"] <= 50,
    }
    replication_pass = all(criteria.values())

    # Age/sex-adjusted heart sensitivity when metadata are complete.
    h_scores = pd.DataFrame({"score": h_info["score"]}).join(h_meta)
    h_scores["HF"] = (h_scores["group"] != "NF").astype(int)
    h_scores["sex_male"] = (h_scores["sex"].str.lower() == "male").astype(int)
    h_scores["group_binary"] = np.where(h_scores["group"] == "NF", "NF", "HF")
    try:
        model = smf.ols("score ~ C(group_binary, Treatment('NF')) + age + sex_male", data=h_scores).fit()
        adjusted = {
            "coef_HF": float(model.params.get("C(group_binary, Treatment('NF'))[T.HF]", np.nan)),
            "p_HF": float(model.pvalues.get("C(group_binary, Treatment('NF'))[T.HF]", np.nan)),
            "n": int(model.nobs),
        }
    except Exception as exc:
        adjusted = {"error": str(exc)}

    summary = {
        "analysis_id": "locked_validation_EUT_IS_v2_20261214",
        "program": "EUT-IS-v2",
        "n_permutations": args.permutations,
        "kidney_GSE30528": {
            "n_samples": len(k_meta),
            "groups": k_meta["group"].value_counts().to_dict(),
            "genes_after_collapse": k_info["genes_after_collapse"],
            "genes_with_frozen_weight": k_info["genes_with_frozen_weight"],
            "effect_DKD_vs_Control": k_eff,
            "random_null": {
                "mean_d": float(k_null.mean()),
                "sd_d": float(k_null.std(ddof=1)),
                "fraction_ge_observed": float(np.mean(k_null >= k_eff["cohens_d"])),
            },
        },
        "heart_GSE57338": {
            "n_samples": len(h_meta),
            "groups": h_meta["group"].value_counts().to_dict(),
            "genes_after_collapse": h_info["genes_after_collapse"],
            "genes_with_frozen_weight": h_info["genes_with_frozen_weight"],
            "effect_HF_vs_NF": h_eff,
            "secondary_DCM_vs_NF": h_dcm,
            "secondary_ICM_vs_NF": h_icm,
            "age_sex_adjusted_HF_sensitivity": adjusted,
            "random_null": {
                "mean_d": float(h_null.mean()),
                "sd_d": float(h_null.std(ddof=1)),
                "fraction_ge_observed": float(np.mean(h_null >= h_eff["cohens_d"])),
            },
        },
        "random_effects_meta": meta,
        "gate_B_external_criteria": criteria,
        "gate_B_external_replication_pass": bool(replication_pass),
        "note": "Generic-injury control scores are not yet included, so this is replication evidence only, not final Gate B completion.",
    }
    pd.DataFrame(
        {"sample": k_info["sample_ids"], "group": k_meta["group"], "score": k_info["score"]}
    ).to_csv(outdir / "GSE30528_locked_scores.csv", index=False)
    h_scores.to_csv(outdir / "GSE57338_locked_scores.csv", index=False)
    (outdir / "locked_validation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
