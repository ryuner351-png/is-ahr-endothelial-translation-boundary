#!/usr/bin/env python3
"""Donor-centered ridge network and transparent in-silico perturbation simulation."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold

from analyze_celltype_modules_v1 import donor_covariates


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
H5AD = PROJECT / "data/raw/GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460_h5ad"
H5AD = PROJECT / "data/raw/GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460.h5ad"
GMT = PROJECT / "data/raw/MSigDB/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"
OUT = PROJECT / "results/virtual_perturbation_v1"
OUT.mkdir(parents=True, exist_ok=True)

REGULATORS = [
    "AHR", "ARNT", "AHRR", "NFE2L2", "HIF1A", "STAT1",
    "NFKB1", "RELA", "JUN", "FOS", "PPARG", "ESR1",
]
M0 = ["CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "F3"]
M1 = ["ICAM1", "SELE", "CCL2", "CXCL8", "IL6", "PTGS2"]


def read_gmt(path: Path):
    out = {}
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            out[p[0]] = p[2:]
    return out


def main():
    gmt = read_gmt(GMT)
    overlap = set(M0 + M1)
    modules = {
        "M0_AHR_core": M0,
        "M1_endothelial_activation": M1,
        "generic_inflammation": [
            g for g in gmt["HALLMARK_TNFA_SIGNALING_VIA_NFKB"] if g not in overlap
        ],
        "generic_ECM_EMT": [
            g
            for g in gmt["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
            if g not in overlap
        ],
        "endothelial_content_proxy": [
            "PECAM1", "VWF", "KDR", "EMCN", "CLDN5", "CDH5", "TEK", "FLT1"
        ],
    }
    outcome_genes = list(dict.fromkeys(g for genes in modules.values() for g in genes))
    all_genes = list(dict.fromkeys(REGULATORS + outcome_genes))

    adata = ad.read_h5ad(H5AD, backed="r")
    obs = adata.obs.copy()
    endothelial = (
        obs["cell_type"].astype(str).str.lower().eq("endothelial cell")
        | obs["author_cell_type"].astype(str).str.upper().eq("ENDO")
    )
    donor_all = obs["donor_id"].astype(str)
    donors = sorted(donor_all.loc[endothelial].unique())
    donor_code_all = donor_all.map({d: i for i, d in enumerate(donors)}).to_numpy()
    feature_names = adata.var["feature_name"].astype(str).to_numpy()
    gene_idx = {}
    missing = []
    for gene in all_genes:
        idx = np.flatnonzero(feature_names == gene)
        if len(idx) != 1:
            missing.append({"gene": gene, "matches": int(len(idx))})
        else:
            gene_idx[gene] = int(idx[0])
    available_genes = [g for g in all_genes if g in gene_idx]
    idx_arr = np.array([gene_idx[g] for g in available_genes], dtype=int)
    code_to_pos = {i: i for i in range(len(donors))}
    cell_chunks, count_chunks, total_chunks, code_chunks = [], [], [], []
    chunk_size = 4096
    ordered_idx = np.array([gene_idx[g] for g in available_genes], dtype=int)
    for start in range(0, adata.n_obs, chunk_size):
        stop = min(start + chunk_size, adata.n_obs)
        mask = endothelial.to_numpy()[start:stop]
        if not mask.any():
            continue
        block = adata.raw.X[start:stop]
        selected = block[mask]
        totals = np.asarray(selected.sum(axis=1)).ravel().astype(float)
        counts = selected[:, ordered_idx].toarray().astype(float)
        count_chunks.append(counts)
        total_chunks.append(totals)
        code_chunks.append(donor_code_all[start:stop][mask])
    counts = np.vstack(count_chunks)
    totals = np.concatenate(total_chunks)
    donor_codes = np.concatenate(code_chunks)
    gene_pos = {g: i for i, g in enumerate(available_genes)}
    missing_regulators = [g for g in REGULATORS if g not in gene_pos]
    available_regulators = [g for g in REGULATORS if g in gene_pos]
    if "AHR" not in available_regulators or "ARNT" not in available_regulators:
        raise RuntimeError("Primary regulators AHR/ARNT are unavailable")

    logcpm = np.log2(counts / totals[:, None] * 1e6 + 1.0)
    # Donor-center each gene, then standardize across endothelial nuclei.
    centered = logcpm.copy()
    for code in np.unique(donor_codes):
        mask = donor_codes == code
        centered[mask] -= centered[mask].mean(axis=0, keepdims=True)
    sd = centered.std(axis=0, ddof=1)
    constant = [available_genes[i] for i in np.flatnonzero(~np.isfinite(sd) | (sd <= 0))]
    keep_cols = np.isfinite(sd) & (sd > 0)
    standardized = centered[:, keep_cols] / sd[keep_cols]
    kept_genes = [g for g, k in zip(available_genes, keep_cols) if k]
    kept_pos = {g: i for i, g in enumerate(kept_genes)}
    available_regulators = [g for g in available_regulators if g in kept_pos]
    outcome_genes = [g for g in outcome_genes if g in kept_pos]
    X = standardized[:, [kept_pos[g] for g in available_regulators]]
    Y = standardized[:, [kept_pos[g] for g in outcome_genes]]
    groups = donor_codes

    alphas = np.logspace(-3, 4, 15)
    cv = GroupKFold(n_splits=len(donors))
    cv_scores = []
    for alpha in alphas:
        fold_mse = []
        for train, test in cv.split(X, Y, groups):
            model = Ridge(alpha=float(alpha), fit_intercept=True)
            model.fit(X[train], Y[train])
            pred = model.predict(X[test])
            fold_mse.append(float(np.mean((pred - Y[test]) ** 2)))
        cv_scores.append(float(np.mean(fold_mse)))
    best_idx = int(np.argmin(cv_scores))
    best_alpha = float(alphas[best_idx])
    model = Ridge(alpha=best_alpha, fit_intercept=True)
    model.fit(X, Y)
    # scikit-learn multi-output Ridge returns outcomes x regulators.
    coef = model.coef_.T  # regulators x outcome genes
    coef_frame = pd.DataFrame(
        coef, index=available_regulators, columns=outcome_genes
    )
    coef_frame.to_csv(OUT / "ridge_regulator_to_gene_coefficients.csv")

    module_target_indices = {
        name: [outcome_genes.index(g) for g in genes if g in outcome_genes]
        for name, genes in modules.items()
    }
    regulator_index = {g: i for i, g in enumerate(available_regulators)}
    quantiles = {}
    for g in available_regulators:
        vals = standardized[:, kept_pos[g]]
        quantiles[g] = {
            "q05": float(np.percentile(vals, 5)),
            "q95": float(np.percentile(vals, 95)),
            "mean": float(vals.mean()),
        }

    # Full-model predictions.
    rows = []
    for regulator in available_regulators:
        current = quantiles[regulator]["mean"]
        for condition, target in [
            ("suppression", quantiles[regulator]["q05"]),
            ("overexpression", quantiles[regulator]["q95"]),
        ]:
            delta = target - current
            coef_row = coef[regulator_index[regulator]].copy()
            if regulator in outcome_genes:
                # Avoid trivial self-expression leakage when the regulator is
                # also a module member, notably AHRR in M0.
                coef_row[outcome_genes.index(regulator)] = 0.0
            predicted = delta * coef_row
            for module, indices in module_target_indices.items():
                rows.append(
                    {
                        "regulator": regulator,
                        "condition": condition,
                        "module": module,
                        "predicted_module_change": float(np.mean(predicted[indices])),
                    }
                )
    predictions = pd.DataFrame(rows)

    # Leave-one-donor-out sensitivity for all regulator-condition-module predictions.
    lodo_records = []
    for held_out in range(len(donors)):
        train_mask = donor_codes != held_out
        m = Ridge(alpha=best_alpha, fit_intercept=True)
        m.fit(X[train_mask], Y[train_mask])
        c = m.coef_.T
        for regulator in available_regulators:
            current = float(X[train_mask, regulator_index[regulator]].mean())
            q05 = float(np.percentile(X[train_mask, regulator_index[regulator]], 5))
            q95 = float(np.percentile(X[train_mask, regulator_index[regulator]], 95))
            for condition, target in [("suppression", q05), ("overexpression", q95)]:
                coef_row = c[regulator_index[regulator]].copy()
                if regulator in outcome_genes:
                    coef_row[outcome_genes.index(regulator)] = 0.0
                predicted = (target - current) * coef_row
                for module, indices in module_target_indices.items():
                    lodo_records.append(
                        {
                            "held_out_donor": donors[held_out],
                            "regulator": regulator,
                            "condition": condition,
                            "module": module,
                            "predicted_module_change": float(
                                np.mean(predicted[indices])
                            ),
                        }
                    )
    lodo = pd.DataFrame(lodo_records)
    agg = (
        lodo.groupby(["regulator", "condition", "module"])["predicted_module_change"]
        .agg(["mean", "std", "min", "max"])
        .reset_index()
        .rename(
            columns={
                "mean": "lodo_mean",
                "std": "lodo_sd",
                "min": "lodo_min",
                "max": "lodo_max",
            }
        )
    )
    predictions = predictions.merge(
        agg, on=["regulator", "condition", "module"], how="left"
    )
    predictions.to_csv(OUT / "virtual_perturbation_predictions.csv", index=False)
    lodo.to_csv(OUT / "virtual_perturbation_lodo_predictions.csv", index=False)
    summary = {
        "method": "donor-centered multi-output ridge regression with GroupKFold alpha selection",
        "interpretation": "Direct-effect, association-based in silico perturbation; not causal CRISPR or CellOracle",
        "n_endothelial_nuclei": int(len(counts)),
        "n_donors": len(donors),
        "candidate_regulators": REGULATORS,
        "available_regulators": available_regulators,
        "missing_or_constant_regulators": sorted(set(REGULATORS) - set(available_regulators)),
        "missing_model_genes": missing,
        "constant_model_genes": constant,
        "n_outcome_genes": len(outcome_genes),
        "alpha_grid": [float(x) for x in alphas],
        "selected_alpha": best_alpha,
        "group_cv_mse": cv_scores,
        "primary_hypotheses": ["AHR suppression", "AHR overexpression", "ARNT suppression", "ARNT overexpression"],
        "prediction_table": str(OUT / "virtual_perturbation_predictions.csv"),
    }
    (OUT / "virtual_perturbation_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        predictions.loc[
            predictions["regulator"].isin(["AHR", "ARNT"])
            & predictions["module"].isin(["M0_AHR_core", "M1_endothelial_activation"])
        ].to_string(index=False)
    )
    print("Selected alpha", best_alpha)


if __name__ == "__main__":
    main()
