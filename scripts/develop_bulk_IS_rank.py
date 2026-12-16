#!/usr/bin/env python3
"""Exploratory Bulk projection of the frozen IS limma ranking.

The sparse Gate A-IS signature failed its pre-specified gene-count threshold.
Per protocol, use the complete moderated-t ranking as a continuous signed-rank
program and test it only in the already-unlocked development cohorts.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def build_weights(limma_csv: Path) -> tuple[pd.Series, dict]:
    df = pd.read_csv(limma_csv)
    df = df.sort_values(["stat", "gene"], ascending=[True, True]).reset_index(drop=True)
    n = len(df)
    df["weight"] = np.linspace(-1.0, 1.0, n)
    return df.set_index("gene")["weight"], {
        "n_genes": n,
        "max": float(df["weight"].max()),
        "min": float(df["weight"].min()),
    }


def effect_vector(score: np.ndarray, mask_a: np.ndarray, mask_b: np.ndarray) -> dict:
    a = score[mask_a]
    b = score[mask_b]
    ma, mb = float(np.mean(a)), float(np.mean(b))
    va, vb = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((len(a) - 1) * va + (len(b) - 1) * vb) / (len(a) + len(b) - 2))
    t, p = stats.ttest_ind(a, b, equal_var=False)
    return {
        "group_a_n": int(len(a)),
        "group_b_n": int(len(b)),
        "mean_a": ma,
        "mean_b": mb,
        "difference": ma - mb,
        "cohens_d": (ma - mb) / sp if sp > 0 else 0.0,
        "welch_t": float(t),
        "p_value": float(p),
    }


def score_from_weights(z: np.ndarray, weights: np.ndarray) -> np.ndarray:
    return (z * weights[:, None]).sum(axis=0) / np.abs(weights).sum()


def random_null(
    z: np.ndarray,
    n_perm: int,
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    out = []
    n_genes, n_samples = z.shape
    chunk = 50
    for start in range(0, n_perm, chunk):
        size = min(chunk, n_perm - start)
        w = np.empty((n_genes, size), dtype=float)
        for j in range(size):
            w[:, j] = rng.permutation(np.linspace(-1.0, 1.0, n_genes))
        # samples x permutations
        scores = z.T @ w / np.abs(w).sum(axis=0)
        a = scores[idx_a, :]
        b = scores[idx_b, :]
        ma, mb = a.mean(axis=0), b.mean(axis=0)
        va, vb = a.var(axis=0, ddof=1), b.var(axis=0, ddof=1)
        na, nb = len(idx_a), len(idx_b)
        sp = np.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
        out.extend(((ma - mb) / sp).tolist())
    return np.asarray(out)


def kidney_cohort(tar_dir: Path, weights: pd.Series, n_perm: int) -> tuple[pd.DataFrame, dict]:
    paths = sorted(tar_dir.glob("*.txt.gz"))
    values, groups, titles = {}, [], []
    for path in paths:
        title = path.name.split("_", 1)[1].replace(".txt.gz", "")
        group = "Advanced_DN" if title.startswith("A") else ("Early_DN" if title.startswith("B") else "Control")
        titles.append(title)
        groups.append(group)
        vals = {}
        with gzip.open(path, "rt", errors="replace") as fh:
            fh.readline()
            for line in fh:
                fields = line.rstrip().split("\t")
                if len(fields) >= 2:
                    try:
                        vals[fields[0]] = float(fields[1])
                    except ValueError:
                        pass
        values[title] = vals
    all_genes = sorted(set.intersection(*(set(v) for v in values.values())))
    program_genes = [g for g in all_genes if g in weights.index]
    mat = np.vstack([[values[t][g] for t in titles] for g in program_genes])
    mu = mat.mean(axis=1, keepdims=True)
    sd = mat.std(axis=1, ddof=1, keepdims=True)
    z = np.divide(mat - mu, sd, out=np.zeros_like(mat), where=sd > 0)
    w = weights.loc[program_genes].to_numpy()
    score = score_from_weights(z, w)
    group_arr = np.asarray(groups)
    mask_adv = group_arr == "Advanced_DN"
    mask_early = group_arr == "Early_DN"
    mask_ctrl = group_arr == "Control"
    mask_dn = mask_adv | mask_early
    effects = {
        "Advanced_DN_vs_Control": effect_vector(score, mask_adv, mask_ctrl),
        "Early_DN_vs_Control": effect_vector(score, mask_early, mask_ctrl),
        "All_DN_vs_Control": effect_vector(score, mask_dn, mask_ctrl),
    }
    null = random_null(
        z,
        n_perm=n_perm,
        idx_a=np.where(mask_adv)[0],
        idx_b=np.where(mask_ctrl)[0],
        seed=20261214,
    )
    obs = effects["Advanced_DN_vs_Control"]["cohens_d"]
    pct_ge = float(np.mean(null >= obs))
    pct_le = float(np.mean(null <= obs))
    sample_df = pd.DataFrame({"sample": titles, "group": groups, "score": score})
    summary = {
        "cohort": "GSE142025",
        "role": "exploratory_development_only",
        "n_samples": len(titles),
        "groups": {g: groups.count(g) for g in sorted(set(groups))},
        "genes_in_cohort": len(all_genes),
        "genes_with_frozen_rank_weight": len(program_genes),
        "effects": effects,
        "random_null": {
            "n_permutations": n_perm,
            "mean_d": float(np.mean(null)),
            "sd_d": float(np.std(null, ddof=1)),
            "fraction_ge_observed": pct_ge,
            "fraction_le_observed": pct_le,
            "reference_contrast": "Advanced_DN_vs_Control",
        },
    }
    return sample_df, summary


def parse_heart_metadata(path: Path) -> pd.DataFrame:
    titles, ages, sexes = [], [], []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") and '"age:' in line:
                ages = [int(x.strip('"').split(":", 1)[1]) for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") and '"Sex:' in line:
                sexes = [x.strip('"').split(":", 1)[1].strip() for x in line.rstrip().split("\t")[1:]]
    return pd.DataFrame({"sample": titles, "age": ages, "sex": sexes}).set_index("sample")


def heart_cohort(rpkm: Path, metadata_path: Path, weights: pd.Series, n_perm: int) -> tuple[pd.DataFrame, dict]:
    meta = parse_heart_metadata(metadata_path)
    rows = {}
    with gzip.open(rpkm, "rt", errors="replace") as fh:
        header = fh.readline().rstrip().split("\t")
        titles = header[2:]
        for line in fh:
            parts = line.rstrip().split("\t")
            symbol = parts[1]
            arr = np.asarray([float(x) for x in parts[2 : 2 + len(titles)]], dtype=float)
            # Deduplicate symbols by highest mean RPKM across all samples.
            m = float(np.mean(arr))
            if symbol not in rows or m > rows[symbol][0]:
                rows[symbol] = (m, arr)
    program_genes = sorted(g for g in rows if g in weights.index)
    mat = np.log2(np.vstack([rows[g][1] for g in program_genes]) + 1.0)
    mu = mat.mean(axis=1, keepdims=True)
    sd = mat.std(axis=1, ddof=1, keepdims=True)
    z = np.divide(mat - mu, sd, out=np.zeros_like(mat), where=sd > 0)
    w = weights.loc[program_genes].to_numpy()
    score = score_from_weights(z, w)
    groups = np.asarray(["NF" if t.startswith("NF") else ("DCM" if t.startswith("DCM") else "ICM") for t in titles])
    mask_nf = groups == "NF"
    mask_dcm = groups == "DCM"
    mask_icm = groups == "ICM"
    mask_hf = mask_dcm | mask_icm
    effects = {
        "HF_vs_NF": effect_vector(score, mask_hf, mask_nf),
        "DCM_vs_NF": effect_vector(score, mask_dcm, mask_nf),
        "ICM_vs_NF": effect_vector(score, mask_icm, mask_nf),
    }
    null = random_null(
        z,
        n_perm=n_perm,
        idx_a=np.where(mask_hf)[0],
        idx_b=np.where(mask_nf)[0],
        seed=20261215,
    )
    obs = effects["HF_vs_NF"]["cohens_d"]
    sample_df = pd.DataFrame({"sample": titles, "group": groups, "score": score})
    sample_df = sample_df.join(meta, on="sample")
    summary = {
        "cohort": "GSE116250",
        "role": "exploratory_development_only",
        "n_samples": len(titles),
        "groups": {g: int((groups == g).sum()) for g in ["NF", "DCM", "ICM"]},
        "genes_in_cohort_symbols": len(rows),
        "genes_with_frozen_rank_weight": len(program_genes),
        "effects": effects,
        "random_null": {
            "n_permutations": n_perm,
            "mean_d": float(np.mean(null)),
            "sd_d": float(np.std(null, ddof=1)),
            "fraction_ge_observed": float(np.mean(null >= obs)),
            "fraction_le_observed": float(np.mean(null <= obs)),
            "reference_contrast": "HF_vs_NF",
        },
    }
    return sample_df, summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limma-csv", required=True)
    ap.add_argument("--kidney-dir", required=True)
    ap.add_argument("--heart-rpkm", required=True)
    ap.add_argument("--heart-meta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--permutations", type=int, default=500)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    weights, weight_info = build_weights(Path(args.limma_csv))
    kidney_scores, kidney_summary = kidney_cohort(
        Path(args.kidney_dir), weights, args.permutations
    )
    heart_scores, heart_summary = heart_cohort(
        Path(args.heart_rpkm), Path(args.heart_meta), weights, args.permutations
    )
    kidney_scores.to_csv(outdir / "GSE142025_IS_rank_scores.csv", index=False)
    heart_scores.to_csv(outdir / "GSE116250_IS_rank_scores.csv", index=False)
    (outdir / "development_summary.json").write_text(
        json.dumps(
            {
                "program": {
                    "name": "EUT-IS-continuous-signed-rank",
                    "source": "GSE34259 limma moderated-t ranking",
                    "weight_definition": "linspace(-1, +1) over the complete frozen ranking",
                    "limits": "Sparse Gate A-IS gene-count threshold failed; this is the protocol fallback, not a sparse signature.",
                    **weight_info,
                },
                "kidney": kidney_summary,
                "heart": heart_summary,
                "status": "EXPLORATORY_DEVELOPMENT_ONLY_NOT_LOCKED_VALIDATION",
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "program": {
                    "name": "EUT-IS-continuous-signed-rank",
                    **weight_info,
                },
                "kidney": kidney_summary,
                "heart": heart_summary,
            },
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
