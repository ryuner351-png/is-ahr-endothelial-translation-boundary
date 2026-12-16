#!/usr/bin/env python3
"""Locked donor-level pseudobulk analysis for CELLTYPE_MODULE_LOCK_20261216_v1."""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.formula.api as smf


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DATA = PROJECT / "data/raw/GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460.h5ad"
PROTOCOL = PROJECT / "protocol/celltype_module_lock_v1.json"
ADDENDUM = PROJECT / "protocol/celltype_module_v1_technical_addendum.json"
OUT = PROJECT / "results/celltype_module_v1"
EXPECTED_SHA256 = "305b43b3d57d3500932ff4b7bb358e762307c0731d87d458618bd34199b819a9"
CHUNK_SIZE = 4096


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, float):
        return None if not math.isfinite(x) else x
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def build_lineages(obs: pd.DataFrame, broad_leukocyte: bool = False) -> pd.Series:
    """Create mutually exclusive lineage labels; retained nuclei count in a listed lineage."""
    cell = obs["cell_type"].astype(str).str.lower()
    author = obs["author_cell_type"].astype(str).str.upper()
    labels = pd.Series(pd.NA, index=obs.index, dtype="object")

    endothelial = (cell == "endothelial cell") | (author == "ENDO")
    labels.loc[endothelial] = "Endothelial"

    if broad_leukocyte:
        leukocyte = (cell == "leukocyte") | (author == "LEUK")
        labels.loc[labels.isna() & leukocyte] = "Leukocyte_broad"
    else:
        myeloid_pattern = r"macrophage|monocyte|myeloid|dendritic|neutrophil|mast"
        myeloid = cell.str.contains(myeloid_pattern, regex=True) | author.str.contains(
            myeloid_pattern, regex=True
        )
        labels.loc[labels.isna() & myeloid] = "Myeloid"

    fibro_pattern = r"fibroblast|mesangial|pericyte|stromal|vascular smooth muscle"
    fibro = cell.str.contains(fibro_pattern, regex=True) | author.str.contains(
        fibro_pattern, regex=True
    )
    labels.loc[labels.isna() & fibro] = "Fibroblast/stromal"

    proximal = (cell == "epithelial cell of proximal tubule") | author.isin(["PT", "PTVCAM1"])
    labels.loc[labels.isna() & proximal] = "RTEC/PCT"
    return labels


def prepare_metadata(obs: pd.DataFrame, lineages: pd.Series, min_n: int):
    meta = pd.DataFrame(index=obs.index)
    meta["donor_id"] = obs["donor_id"].astype(str)
    meta["disease_label"] = obs["disease"].astype(str)
    meta["lineage"] = lineages
    counts = (
        meta.dropna(subset=["lineage"])
        .groupby(["donor_id", "lineage"], observed=True)
        .size()
        .rename("n_nuclei")
        .reset_index()
    )
    eligible = counts.loc[counts["n_nuclei"] >= min_n].copy()
    eligible["sample_key"] = eligible["donor_id"] + "||" + eligible["lineage"]
    eligible["include"] = True
    meta = meta.merge(
        eligible[["donor_id", "lineage", "sample_key", "n_nuclei", "include"]],
        on=["donor_id", "lineage"],
        how="left",
    )
    return meta, counts, eligible


def donor_covariates(obs: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for donor, g in obs.groupby("donor_id", observed=True):
        diseases = sorted(g["disease"].astype(str).unique())
        sexes = sorted(g["sex"].astype(str).unique())
        stages = sorted(g["development_stage"].astype(str).unique())
        ages = sorted(
            {
                int(m.group(1))
                for s in stages
                if (m := re.search(r"(\d+)", s)) is not None
            }
        )
        if len(diseases) != 1 or len(sexes) != 1 or len(ages) != 1:
            raise ValueError(
                f"Non-unique donor metadata for {donor}: disease={diseases}, sex={sexes}, age={ages}"
            )
        rows.append(
            {
                "donor_id": str(donor),
                "disease": 1 if diseases[0] == "type 2 diabetes mellitus" else 0,
                "disease_label": diseases[0],
                "sex": sexes[0],
                "sex_male": 1 if sexes[0] == "male" else 0,
                "age": ages[0],
            }
        )
    return pd.DataFrame(rows)


def stream_pseudobulks(adata, meta: pd.DataFrame, gene_symbols: list[str], gene_to_col: dict):
    """Sum total and locked-gene raw counts by eligible donor x lineage."""
    var_names = adata.raw.var["feature_name"].astype(str).to_numpy()
    gene_indices = []
    for gene in gene_symbols:
        idx = np.flatnonzero(var_names == gene)
        if len(idx) != 1:
            raise ValueError(f"Locked gene {gene} has {len(idx)} feature_name matches")
        gene_indices.append(int(idx[0]))
    gene_indices = np.asarray(gene_indices, dtype=int)

    key_to_i = {key: i for i, key in enumerate(meta.loc[meta["include"] == True, "sample_key"].drop_duplicates())}
    n_by_key = (
        meta.loc[meta["include"] == True]
        .drop_duplicates("sample_key")
        .set_index("sample_key")["n_nuclei"]
        .astype(int)
        .to_dict()
    )
    keys = meta["sample_key"].fillna("").to_numpy()
    sample_codes = np.asarray([key_to_i.get(k, -1) for k in keys], dtype=int)
    ns = len(key_to_i)
    n_genes = len(gene_symbols)
    lib_sums = np.zeros(ns, dtype=np.float64)
    gene_sums = np.zeros((ns, n_genes), dtype=np.float64)

    for start in range(0, adata.n_obs, CHUNK_SIZE):
        stop = min(start + CHUNK_SIZE, adata.n_obs)
        block = adata.raw.X[start:stop, :]
        codes = sample_codes[start:stop]
        row_sums = np.asarray(block.sum(axis=1)).ravel().astype(np.float64)
        locked = block[:, gene_indices].toarray().astype(np.float64)
        for code in np.unique(codes[codes >= 0]):
            take = codes == code
            lib_sums[code] += row_sums[take].sum()
            gene_sums[code, :] += locked[take, :].sum(axis=0)

    rows = []
    for key, i in key_to_i.items():
        donor, lineage = key.split("||", 1)
        row = {
            "sample_key": key,
            "donor_id": donor,
            "lineage": lineage,
            "n_nuclei": n_by_key[key],
            "library_size": lib_sums[i],
        }
        for j, gene in enumerate(gene_symbols):
            row[gene] = gene_sums[i, j]
        rows.append(row)
    return pd.DataFrame(rows)


def compute_scores(pb: pd.DataFrame, covariates: pd.DataFrame, protocol: dict):
    m = pb.merge(covariates, on="donor_id", how="left", validate="many_to_one")
    A = protocol["module_A_endothelial"]
    B = protocol["module_B_RTEC"]
    module_a_genes = list(
        dict.fromkeys(
            A["AHR_core"]
            + A["endothelial_activation"]
            + A["metabolic_ER_stress_reprogramming"]
        )
    )
    module_b_genes = list(
        dict.fromkeys(
            B["primary_core"]["down"]
            + B["primary_core"]["up"]
            + B["secondary_inflammatory_poising"]["up"]
        )
    )

    logcpm = m.copy()
    for gene in module_a_genes + module_b_genes:
        logcpm[gene] = np.log2(m[gene] / m["library_size"] * 1e6 + 1.0)

    z_rows = []
    availability = {}
    for lineage, idx in m.groupby("lineage").groups.items():
        g = m.loc[idx].copy()
        lc = logcpm.loc[idx].copy()
        z = pd.DataFrame(
            {
                "sample_key": g["sample_key"].to_numpy(),
                "donor_id": g["donor_id"].to_numpy(),
                "lineage": lineage,
            }
        )
        constant_genes = []
        for gene in module_a_genes + module_b_genes:
            vals = lc[gene].to_numpy(dtype=float)
            sd = np.std(vals, ddof=1) if len(vals) > 1 else np.nan
            if not np.isfinite(sd) or sd == 0:
                z[f"z__{gene}"] = np.nan
                constant_genes.append(gene)
            else:
                z[f"z__{gene}"] = (vals - np.mean(vals)) / sd
        availability[lineage] = {
            "n_donors": len(g),
            "constant_or_nonestimable_genes": constant_genes,
        }

        if lineage in A["lineages"] or lineage == "Leukocyte_broad":
            for module_name, genes in [
                ("AHR_core", A["AHR_core"]),
                ("endothelial_activation", A["endothelial_activation"]),
                (
                    "metabolic_ER_stress_reprogramming",
                    A["metabolic_ER_stress_reprogramming"],
                ),
            ]:
                cols = [f"z__{x}" for x in genes]
                z[f"A_{module_name}"] = z[cols].mean(axis=1, skipna=True)
            z["Module_A"] = z[
                [
                    "A_AHR_core",
                    "A_endothelial_activation",
                    "A_metabolic_ER_stress_reprogramming",
                ]
            ].mean(axis=1, skipna=True)
        if lineage == "RTEC/PCT":
            z["B_core"] = z[
                [
                    f"z__{g}" for g in B["primary_core"]["up"]
                ]
            ].mean(axis=1, skipna=True) - z[
                f"z__{B['primary_core']['down'][0]}"
            ]
            z["B_inflammatory_poising"] = z[
                [f"z__{g}" for g in B["secondary_inflammatory_poising"]["up"]]
            ].mean(axis=1, skipna=True)
            z["B_EZH2_alone"] = z["z__EZH2"]
        z_rows.append(z)

    scores = pd.concat(z_rows, ignore_index=True)
    scores = scores.merge(
        m[
            [
                "sample_key",
                "disease",
                "disease_label",
                "age",
                "sex",
                "sex_male",
                "library_size",
                "n_nuclei",
            ]
        ],
        on="sample_key",
        how="left",
    )
    return m, logcpm, scores, availability


def cohen_d_ci(control: np.ndarray, disease: np.ndarray):
    n1, n2 = len(control), len(disease)
    m1, m2 = np.mean(control), np.mean(disease)
    s1, s2 = np.std(control, ddof=1), np.std(disease, ddof=1)
    df = n1 + n2 - 2
    pooled = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / df)
    d = (m2 - m1) / pooled if pooled > 0 else np.nan
    rng = np.random.default_rng(20261216)
    boot = []
    for _ in range(10000):
        bc = rng.choice(control, size=n1, replace=True)
        bd = rng.choice(disease, size=n2, replace=True)
        bv1, bv2 = np.var(bc, ddof=1), np.var(bd, ddof=1)
        bpooled = math.sqrt(((n1 - 1) * bv1 + (n2 - 1) * bv2) / df)
        if bpooled > 0:
            boot.append((np.mean(bd) - np.mean(bc)) / bpooled)
    if len(boot) >= 2:
        d_lo, d_hi = np.percentile(boot, [2.5, 97.5])
    else:
        d_lo = d_hi = np.nan
    return {
        "control_mean": float(m1),
        "disease_mean": float(m2),
        "difference": float(m2 - m1),
        "cohen_d": float(d),
        "cohen_d_ci95": [float(d_lo), float(d_hi)],
        "cohen_d_ci95_method": "donor-resampling percentile bootstrap; 10000 replicates; seed 20261216",
    }


def descriptive_effects(scores: pd.DataFrame, outcome: str, lineage: str):
    g = scores.loc[(scores["lineage"] == lineage) & scores[outcome].notna()].copy()
    c = g.loc[g["disease"] == 0, outcome].to_numpy(float)
    d = g.loc[g["disease"] == 1, outcome].to_numpy(float)
    if len(c) < 2 or len(d) < 2:
        return {"n_control": len(c), "n_disease": len(d)}
    result = {"n_control": len(c), "n_disease": len(d)}
    result.update(cohen_d_ci(c, d))
    return result


def holm(pvals: dict[str, float]):
    finite = {k: v for k, v in pvals.items() if v is not None and np.isfinite(v)}
    ordered = sorted(finite.items(), key=lambda kv: kv[1])
    m = len(ordered)
    out, running = {}, 0.0
    for rank, (key, p) in enumerate(ordered, start=1):
        adj = min(1.0, max(running, (m - rank + 1) * p))
        running = adj
        out[key] = adj
    return out


def bh(pvals: dict[str, float]):
    finite = {k: v for k, v in pvals.items() if v is not None and np.isfinite(v)}
    ordered = sorted(finite.items(), key=lambda kv: kv[1])
    m = len(ordered)
    out = {}
    running = 1.0
    for rank in range(m, 0, -1):
        key, p = ordered[rank - 1]
        running = min(running, p * m / rank)
        out[key] = min(1.0, running)
    return out


def fit_module_a(scores: pd.DataFrame, lineages: list[str]):
    df = scores.loc[scores["lineage"].isin(lineages) & scores["Module_A"].notna()].copy()
    observed = [x for x in lineages if x in set(df["lineage"])]
    df["lineage"] = pd.Categorical(df["lineage"], categories=observed)
    formula = "Module_A ~ disease * lineage + age + sex_male"
    warnings_emitted = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = smf.mixedlm(formula, df, groups=df["donor_id"])
            # Protocol fixes REML and the model, not a non-default numerical
            # optimizer. Use statsmodels' standard BFGS optimizer.
            fit = model.fit(reml=True, maxiter=1000)
        warnings_emitted = [str(w.message) for w in caught]
        params = fit.params.to_dict()
        bse = fit.bse.to_dict()
        zval = fit.tvalues.to_dict()
        pval = fit.pvalues.to_dict()
        ci = fit.conf_int()
        coefficients = {
            name: {
                "estimate": params[name],
                "se": bse[name],
                "z": zval[name],
                "p_two_sided": pval[name],
                "ci95": [ci.loc[name, 0], ci.loc[name, 1]],
            }
            for name in params
        }
        re_var = float(np.asarray(fit.cov_re)[0, 0])
        return {
            "formula": formula,
            "reference_lineage": observed[0],
            "observed_lineages": observed,
            "n_observations": int(len(df)),
            "n_donors": int(df["donor_id"].nunique()),
            "converged": bool(fit.converged),
            "warnings": warnings_emitted,
            "random_intercept_variance": re_var,
            "coefficients": coefficients,
        }
    except Exception as exc:
        return {
            "formula": formula,
            "reference_lineage": observed[0] if observed else None,
            "observed_lineages": observed,
            "n_observations": int(len(df)),
            "n_donors": int(df["donor_id"].nunique()),
            "converged": False,
            "error": repr(exc),
            "warnings": warnings_emitted,
        }


def fit_module_b(scores: pd.DataFrame):
    df = scores.loc[scores["lineage"] == "RTEC/PCT"].copy()
    formula = "outcome ~ disease + age + sex_male"
    outputs, pvals = {}, {}
    for outcome in ["B_core", "B_inflammatory_poising", "B_EZH2_alone"]:
        g = df.loc[df[outcome].notna(), ["donor_id", "disease", "age", "sex_male", outcome]].copy()
        g = g.rename(columns={outcome: "outcome"})
        fit = smf.ols(formula, data=g).fit()
        row = fit.params["disease"]
        ci = fit.conf_int().loc["disease"]
        outputs[outcome] = {
            "formula": formula,
            "n_donors": int(len(g)),
            "n_control": int((g["disease"] == 0).sum()),
            "n_disease": int((g["disease"] == 1).sum()),
            "disease_coefficient": row,
            "se": fit.bse["disease"],
            "t": fit.tvalues["disease"],
            "p_two_sided": fit.pvalues["disease"],
            "ci95": [ci.iloc[0], ci.iloc[1]],
            "model_r2": fit.rsquared,
            "descriptive_standardized_effect": descriptive_effects(
                scores, outcome, "RTEC/PCT"
            ),
        }
        pvals[outcome] = float(fit.pvalues["disease"])
    qvals = bh(pvals)
    for outcome, q in qvals.items():
        outputs[outcome]["bh_q"] = q
    return outputs


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    actual_sha = sha256(PROTOCOL)
    if actual_sha != EXPECTED_SHA256:
        raise RuntimeError(f"Protocol hash mismatch: {actual_sha}")
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    addendum = json.loads(ADDENDUM.read_text(encoding="utf-8"))
    if addendum["parent_sha256"] != actual_sha:
        raise RuntimeError("Technical addendum parent hash mismatch")

    adata = ad.read_h5ad(DATA, backed="r")
    obs = adata.obs.copy()
    covariates = donor_covariates(obs)
    min_n = int(protocol["dataset"]["minimum_nuclei_per_donor_lineage"])

    A = protocol["module_A_endothelial"]
    B = protocol["module_B_RTEC"]
    module_a_genes = list(
        dict.fromkeys(
            A["AHR_core"]
            + A["endothelial_activation"]
            + A["metabolic_ER_stress_reprogramming"]
        )
    )
    module_b_genes = list(
        dict.fromkeys(
            B["primary_core"]["down"]
            + B["primary_core"]["up"]
            + B["secondary_inflammatory_poising"]["up"]
        )
    )
    gene_symbols = list(dict.fromkeys(module_a_genes + module_b_genes))
    var_names = adata.raw.var["feature_name"].astype(str).to_numpy()
    missing_genes = sorted(g for g in gene_symbols if int((var_names == g).sum()) == 0)
    ambiguous_genes = {
        g: int((var_names == g).sum()) for g in gene_symbols if int((var_names == g).sum()) > 1
    }
    if missing_genes or ambiguous_genes:
        raise RuntimeError(f"Gene mapping failure: missing={missing_genes}, ambiguous={ambiguous_genes}")

    strict_labels = build_lineages(obs, broad_leukocyte=False)
    strict_meta, strict_counts, strict_eligible = prepare_metadata(obs, strict_labels, min_n)
    if strict_eligible.empty:
        raise RuntimeError("No donor-lineage sample passes the locked minimum")
    strict_pb = stream_pseudobulks(adata, strict_meta, gene_symbols, {})
    _, strict_lcpm, strict_scores, strict_avail = compute_scores(
        strict_pb, covariates, protocol
    )

    broad_labels = build_lineages(obs, broad_leukocyte=True)
    broad_meta, broad_counts, broad_eligible = prepare_metadata(obs, broad_labels, min_n)
    broad_pb_sparse = broad_meta.loc[broad_meta["include"] == True]
    # The locked-gene pseudobulk counts are not rerun: broad leukocyte adds one bucket.
    broad_meta_only = broad_meta
    # Parameter-order contract: gene_symbols is stable.
    broad_pb = stream_pseudobulks(adata, broad_meta_only, gene_symbols, {})
    _, broad_lcpm, broad_scores, broad_avail = compute_scores(
        broad_pb, covariates, protocol
    )

    strict_lineages = ["Endothelial", "Myeloid", "Fibroblast/stromal"]
    strict_a_model = fit_module_a(strict_scores, strict_lineages)
    sensitivity_lineages = [
        "Endothelial",
        "Leukocyte_broad",
        "Fibroblast/stromal",
    ]
    broad_a_model = fit_module_a(broad_scores, sensitivity_lineages)

    def interaction_summary(model, comparator):
        if "coefficients" not in model:
            return {"evaluable": False, "reason": model.get("error", "model failed")}
        expected = f"disease:lineage[T.{comparator}]"
        c = model["coefficients"].get(expected)
        if c is None:
            return {"evaluable": False, "reason": f"missing coefficient {expected}"}
        return {
            "evaluable": True,
            "coefficient_name": expected,
            "estimate": c["estimate"],
            "ci95": c["ci95"],
            "p_two_sided": c["p_two_sided"],
            "supports_endothelial_stronger_if_negative": bool(c["estimate"] < 0),
        }

    strict_interactions = {
        "endothelial_vs_myeloid": interaction_summary(strict_a_model, "Myeloid"),
        "endothelial_vs_fibroblast_stromal": interaction_summary(
            strict_a_model, "Fibroblast/stromal"
        ),
    }
    strict_p = {
        k: v.get("p_two_sided")
        for k, v in strict_interactions.items()
        if v.get("evaluable")
    }
    strict_holm = holm(strict_p)
    for k, q in strict_holm.items():
        strict_interactions[k]["holm_q_over_evaluable_locked_contrasts"] = q

    broad_interactions = {
        "endothelial_vs_leukocyte_broad": interaction_summary(
            broad_a_model, "Leukocyte_broad"
        ),
        "endothelial_vs_fibroblast_stromal": interaction_summary(
            broad_a_model, "Fibroblast/stromal"
        ),
    }
    broad_p = {
        k: v.get("p_two_sided")
        for k, v in broad_interactions.items()
        if v.get("evaluable")
    }
    broad_holm = holm(broad_p)
    for k, q in broad_holm.items():
        broad_interactions[k]["holm_q_separate_sensitivity_adjustment"] = q

    module_b = fit_module_b(strict_scores)
    b_directional = {
        "B_core": module_b["B_core"]["disease_coefficient"] > 0
        and module_b["B_core"]["bh_q"] < 0.05,
        "B_inflammatory_poising": module_b["B_inflammatory_poising"]["disease_coefficient"]
        > 0
        and module_b["B_inflammatory_poising"]["bh_q"] < 0.05,
        "B_EZH2_alone": module_b["B_EZH2_alone"]["disease_coefficient"] < 0
        and module_b["B_EZH2_alone"]["bh_q"] < 0.05,
    }

    strict_route1_eligible = all(v.get("evaluable") for v in strict_interactions.values())
    strict_route1 = (
        strict_route1_eligible
        and all(
            v.get("supports_endothelial_stronger_if_negative")
            and v.get("holm_q_over_evaluable_locked_contrasts", 1) < 0.05
            for v in strict_interactions.values()
        )
    )
    broad_route1_sensitivity = all(
        v.get("supports_endothelial_stronger_if_negative")
        and v.get("holm_q_separate_sensitivity_adjustment", 1) < 0.05
        for v in broad_interactions.values()
    )
    route2_signal = any(b_directional.values())
    selected_route = (
        "route_1" if strict_route1 else "route_2" if route2_signal else "route_3"
    )

    strict_scores.to_csv(OUT / "module_scores_strict_v1.csv", index=False)
    broad_scores.to_csv(OUT / "module_scores_leukocyte_sensitivity_v1.csv", index=False)
    strict_pb.to_csv(OUT / "pseudobulk_counts_strict_v1.csv", index=False)
    broad_pb.to_csv(OUT / "pseudobulk_counts_leukocyte_sensitivity_v1.csv", index=False)
    strict_counts.to_csv(OUT / "nuclei_counts_strict_v1.csv", index=False)
    broad_counts.to_csv(OUT / "nuclei_counts_leukocyte_sensitivity_v1.csv", index=False)

    result = {
        "protocol_id": protocol["protocol_id"],
        "protocol_path": str(PROTOCOL),
        "protocol_sha256_verified": actual_sha,
        "technical_addendum": addendum,
        "dataset": str(DATA),
        "input_shape": {
            "n_nuclei": int(adata.n_obs),
            "n_features": int(adata.n_vars),
            "raw_shape": [int(x) for x in adata.raw.shape],
        },
        "gene_mapping": {
            "locked_unique_genes": len(gene_symbols),
            "missing": missing_genes,
            "ambiguous": ambiguous_genes,
        },
        "donor_covariates": covariates.to_dict(orient="records"),
        "nuclei_counts": {
            "strict": strict_counts.to_dict(orient="records"),
            "leukocyte_sensitivity": broad_counts.to_dict(orient="records"),
        },
        "eligible_samples": {
            "strict": strict_eligible[["donor_id", "lineage", "n_nuclei"]].to_dict(
                orient="records"
            ),
            "leukocyte_sensitivity": broad_eligible[
                ["donor_id", "lineage", "n_nuclei"]
            ].to_dict(orient="records"),
        },
        "score_gene_availability": {
            "strict": strict_avail,
            "leukocyte_sensitivity": broad_avail,
        },
        "module_A_descriptive_effects": {
            lineage: descriptive_effects(strict_scores, "Module_A", lineage)
            for lineage in ["Endothelial", "Fibroblast/stromal"]
        }
        | {
            "Leukocyte_broad_sensitivity": descriptive_effects(
                broad_scores, "Module_A", "Leukocyte_broad"
            )
        },
        "module_A_mixedlm_strict": strict_a_model,
        "module_A_interactions_strict": strict_interactions,
        "module_A_mixedlm_leukocyte_sensitivity": broad_a_model,
        "module_A_interactions_leukocyte_sensitivity": broad_interactions,
        "module_B_OLS": module_b,
        "module_B_directional_BH_significant": b_directional,
        "route_decision": {
            "selected_route": selected_route,
            "selected_route_label_zh": {
                "route_1": "路线1：跨器官心肾共享主线",
                "route_2": "路线2：转回肾脏主战场",
                "route_3": "路线3：保留限定性/阴性报告，停止强阳性挽救",
            }[selected_route],
            "locked_route1_satisfied": strict_route1,
            "locked_route1_evaluable": strict_route1_eligible,
            "route1_reason": (
                "两者锁定交互均需可估计、方向为内皮更强且Holm显著"
                if strict_route1_eligible
                else "锁定髓系映射在本数据中无合格供体；不能宣称满足路线1的髓系比较"
            ),
            "broad_leukocyte_sensitivity_only_satisfies_route1_pattern": broad_route1_sensitivity,
            "module_B_any_directional_bh_signal": route2_signal,
            "interpretive_rule": "敏感性结果不能替代锁定髓系证据；若严格路线1不可评估，只能依据肾脏重塑结果选择路线2暂定方向，或保留路线3。",
        },
    }
    (OUT / "analysis_results_v1.json").write_text(
        json.dumps(jsonable(result), ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print(
        json.dumps(
            jsonable(
                {
                    "output": str(OUT),
                    "protocol_sha256": actual_sha,
                    "n_eligible_strict": len(strict_eligible),
                    "n_eligible_broad_sensitivity": len(broad_eligible),
                    "module_A_strict_model": {
                        "converged": strict_a_model.get("converged"),
                        "warnings": strict_a_model.get("warnings"),
                        "interactions": strict_interactions,
                    },
                    "module_A_broad_sensitivity": broad_interactions,
                    "module_B": {
                        k: {
                            "disease_coefficient": v["disease_coefficient"],
                            "ci95": v["ci95"],
                            "p_two_sided": v["p_two_sided"],
                            "bh_q": v["bh_q"],
                            "cohen_d": v["descriptive_standardized_effect"].get(
                                "cohen_d"
                            ),
                        }
                        for k, v in module_b.items()
                    },
                    "route_decision": result["route_decision"],
                }
            ),
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
