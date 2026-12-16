#!/usr/bin/env python3
"""Exploratory module-decoupling extension with snRNA and external kidney bulk contexts."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.stats as st

from analyze_celltype_modules_v1 import (
    bh,
    build_lineages,
    cohen_d_ci,
    donor_covariates,
    prepare_metadata,
    stream_pseudobulks,
)


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DATA_ROOT = PROJECT / "data"
LOCK_PROTOCOL = PROJECT / "protocol/celltype_module_lock_v1.json"
EXT_PROTOCOL = PROJECT / "protocol/module_decoupling_extension_v1.md"
LOCK_SHA = "305b43b3d57d3500932ff4b7bb358e762307c0731d87d458618bd34199b819a9"
EXT_SHA = "d1300d0e76b0c56f8d33e6a987e1be1a2a9afa6ff98b922f1fc03494d5f9c481"
H5AD = DATA_ROOT / "raw/GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460.h5ad"
GMT = DATA_ROOT / "raw/MSigDB/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"
NCBI_INFO = DATA_ROOT / "raw/NCBI_gene/Homo_sapiens.gene_info.gz"
OUT = PROJECT / "results/module_decoupling_v1"
SEED = 20261216


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_gmt(path: Path, wanted: set[str]) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[0] in wanted:
                out[parts[0]] = parts[2:]
    missing = sorted(wanted - set(out))
    if missing:
        raise RuntimeError(f"MSigDB sets missing: {missing}")
    return out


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


def standardized_effect(case: np.ndarray, control: np.ndarray, outcome: str):
    case = np.asarray(case, dtype=float)
    control = np.asarray(control, dtype=float)
    case = case[np.isfinite(case)]
    control = control[np.isfinite(control)]
    if len(case) < 2 or len(control) < 2:
        return {
            "outcome": outcome,
            "n_disease": int(len(case)),
            "n_control": int(len(control)),
            "estimable": False,
        }
    out = cohen_d_ci(control, case)
    welch = st.ttest_ind(case, control, equal_var=False)
    return {
        "outcome": outcome,
        "n_disease": int(len(case)),
        "n_control": int(len(control)),
        "estimable": True,
        "control_mean": out["control_mean"],
        "disease_mean": out["disease_mean"],
        "difference_disease_minus_control": out["difference"],
        "cohen_d": out["cohen_d"],
        "cohen_d_ci95": out["cohen_d_ci95"],
        "welch_t": float(welch.statistic),
        "welch_p_two_sided": float(welch.pvalue),
        "bootstrap_note": out["cohen_d_ci95_method"],
    }


def load_ncbi_entrez_map(path: Path) -> dict[str, str]:
    mapping = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx_id = header.index("GeneID")
        idx_symbol = header.index("Symbol")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > max(idx_id, idx_symbol) and parts[0] == "9606":
                mapping[parts[idx_id]] = parts[idx_symbol]
    if not mapping:
        raise RuntimeError("NCBI Entrez map empty")
    return mapping


def valid_symbol(value: str) -> bool:
    value = value.strip()
    return bool(value) and value not in {"---", "NA", "N/A"} and not any(
        token in value for token in ("///", ";", ",")
    )


def read_platform_annotation(
    path: Path, mode: str, entrez_map: dict[str, str] | None = None
) -> dict[str, list[str]]:
    mapping: dict[str, list[str]] = {}
    header = None
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_table:
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
                continue
            if len(fields) < 2:
                continue
            probe = fields[0].strip()
            if mode == "symbol_col2":
                symbol = fields[2].strip()
            elif mode == "symbol_named":
                pos = header.index("Symbol")
                symbol = fields[pos].strip()
            elif mode == "entrez":
                pos = header.index("ENTREZ_GENE_ID")
                gene_id = fields[pos].strip()
                symbol = (entrez_map or {}).get(gene_id, "")
            else:
                raise ValueError(mode)
            if not probe or not valid_symbol(symbol):
                continue
            mapping.setdefault(probe, [])
            if symbol not in mapping[probe]:
                mapping[probe].append(symbol)
    return {p: s for p, s in mapping.items() if len(s) == 1}


def read_series_metadata(path: Path):
    titles, geos, chars = [], [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                geos = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append(
                    [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                )
            elif line.startswith('"ID_REF"'):
                break
    return titles, geos, chars


def get_char_map(index: int, chars: list[list[str]]) -> dict[str, str]:
    out = {}
    for row in chars:
        if index < len(row) and ":" in row[index]:
            k, v = row[index].split(":", 1)
            out[k.strip().lower()] = v.strip()
    return out


def read_series_targets(
    path: Path, target_probes: set[str]
) -> tuple[list[str], list[str], dict[str, np.ndarray]]:
    titles, geos, chars = read_series_metadata(path)
    values: dict[str, np.ndarray] = {}
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith('"ID_REF"'):
                in_table = True
                continue
            if not in_table:
                continue
            if line.startswith("!"):
                break
            fields = line.rstrip("\r\n").split("\t")
            if not fields:
                continue
            probe = fields[0].strip('"')
            if probe not in target_probes or len(fields) != len(geos) + 1:
                continue
            try:
                arr = np.asarray([float(x) for x in fields[1:]], dtype=float)
            except ValueError:
                continue
            if np.all(np.isfinite(arr)):
                values[probe] = arr
    if not values:
        raise RuntimeError(f"No target probes read from {path}")
    return titles, geos, values


def collapse_target_genes(
    values: dict[str, np.ndarray],
    probe_map: dict[str, list[str]],
    target_symbols: set[str],
) -> tuple[dict[str, dict], dict]:
    candidates: dict[str, list[tuple[float, str, np.ndarray]]] = {}
    for probe, arr in values.items():
        symbol = (probe_map.get(probe) or [None])[0]
        if symbol not in target_symbols:
            continue
        q75, q25 = np.percentile(arr, [75, 25])
        candidates.setdefault(symbol, []).append((float(q75 - q25), probe, arr))
    selected, constant, unavailable = {}, [], []
    for symbol in sorted(target_symbols):
        entries = candidates.get(symbol, [])
        if not entries:
            unavailable.append(symbol)
            continue
        entries.sort(key=lambda x: (x[0], x[1]))
        iqr, probe, arr = entries[-1]
        if iqr <= 0:
            constant.append(symbol)
            continue
        selected[symbol] = {
            "probe": probe,
            "iqr_all_samples": iqr,
            "values_all_samples": arr,
            "n_candidate_probes": len(entries),
        }
    return selected, {
        "missing_symbols": unavailable,
        "constant_symbols": constant,
        "n_candidate_probes": len(candidates),
    }


def zscore_rows(expression: dict[str, np.ndarray], genes: list[str]) -> tuple[np.ndarray, list[str]]:
    available, rows = [], []
    for gene in genes:
        if gene not in expression:
            continue
        arr = np.asarray(expression[gene], dtype=float)
        sd = np.std(arr, ddof=1)
        if not np.isfinite(sd) or sd <= 0:
            continue
        available.append(gene)
        rows.append((arr - arr.mean()) / sd)
    if not rows:
        return np.empty((0, 0)), []
    return np.vstack(rows), available


def score_modules_from_expression(
    expression: dict[str, np.ndarray], modules: dict[str, list[str]]
) -> tuple[pd.DataFrame, dict]:
    n = len(next(iter(expression.values())))
    out = pd.DataFrame(index=np.arange(n))
    details = {}
    for module, genes in modules.items():
        z, available = zscore_rows(expression, genes)
        if z.shape[0] == 0:
            out[module] = np.nan
        else:
            out[module] = z.mean(axis=0)
        details[module] = {
            "prespecified_genes": len(genes),
            "available_nonconstant_genes": len(available),
            "available_genes": available,
            "missing_or_constant_genes": sorted(set(genes) - set(available)),
        }
    return out, details


def random_effects(effects: list[dict]) -> dict:
    usable = [e for e in effects if e.get("estimable") and np.isfinite(e.get("cohen_d", np.nan))]
    if len(usable) < 2:
        return {"n_contexts": len(usable), "estimable": False}
    yi = np.asarray([e["cohen_d"] for e in usable], dtype=float)
    ni1 = np.asarray([e["n_disease"] for e in usable], dtype=float)
    ni2 = np.asarray([e["n_control"] for e in usable], dtype=float)
    vi = (ni1 + ni2) / (ni1 * ni2) + yi**2 / (2 * (ni1 + ni2))
    wi = 1 / vi
    fixed = np.sum(wi * yi) / np.sum(wi)
    q = np.sum(wi * (yi - fixed) ** 2)
    df = len(yi) - 1
    c = np.sum(wi) - np.sum(wi**2) / np.sum(wi)
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    wr = 1 / (vi + tau2)
    mu = np.sum(wr * yi) / np.sum(wr)
    se = math.sqrt(1 / np.sum(wr))
    i2 = max(0.0, (q - df) / q * 100) if q > 0 else 0.0
    return {
        "n_contexts": int(len(usable)),
        "estimable": True,
        "random_effects_d": float(mu),
        "se": float(se),
        "ci95": [float(mu - 1.96 * se), float(mu + 1.96 * se)],
        "Q": float(q),
        "I2_percent": float(i2),
        "tau2": float(tau2),
        "note": "Descriptive DerSimonian-Laird summary; not a substitute for cross-organ or endothelial validation.",
    }


def module_gene_sets(lock: dict, gmt: dict[str, list[str]]):
    A = lock["module_A_endothelial"]
    module_genes = set(A["AHR_core"] + A["endothelial_activation"] + A["metabolic_ER_stress_reprogramming"])
    generic_raw = {
        "generic_inflammation": gmt["HALLMARK_TNFA_SIGNALING_VIA_NFKB"],
        "generic_ECM_EMT": gmt["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"],
    }
    overlap = {
        k: sorted(set(v) & module_genes) for k, v in generic_raw.items()
    }
    modules = {
        "AHR_core": A["AHR_core"],
        "endothelial_activation": A["endothelial_activation"],
        "metabolic_ER_stress_reprogramming": A[
            "metabolic_ER_stress_reprogramming"
        ],
        "generic_inflammation": [g for g in generic_raw["generic_inflammation"] if g not in module_genes],
        "generic_ECM_EMT": [g for g in generic_raw["generic_ECM_EMT"] if g not in module_genes],
        "endothelial_content_proxy": [
            "PECAM1",
            "VWF",
            "KDR",
            "EMCN",
            "CLDN5",
            "CDH5",
            "TEK",
            "FLT1",
        ],
    }
    return modules, overlap


def analyze_snrna(lock: dict, modules: dict[str, list[str]]):
    obs = ad.read_h5ad(H5AD, backed="r").obs.copy()
    labels = build_lineages(obs, broad_leukocyte=False)
    min_n = int(lock["dataset"]["minimum_nuclei_per_donor_lineage"])
    meta, counts, eligible = prepare_metadata(obs, labels, min_n)
    target_symbols = list(dict.fromkeys(g for genes in modules.values() for g in genes))
    feature_names = ad.read_h5ad(H5AD, backed="r").raw.var["feature_name"].astype(str).to_numpy()
    available_unique = [
        g for g in target_symbols if int((feature_names == g).sum()) == 1
    ]
    missing_or_ambiguous = {
        g: int((feature_names == g).sum())
        for g in target_symbols
        if int((feature_names == g).sum()) != 1
    }
    adata = ad.read_h5ad(H5AD, backed="r")
    pb = stream_pseudobulks(adata, meta, available_unique, {})
    pb = pb.merge(donor_covariates(obs), on="donor_id", how="left", validate="many_to_one")

    score_parts = []
    availability = {}
    for lineage, g in pb.groupby("lineage"):
        expression = {}
        for gene in available_unique:
            logcpm = np.log2(g[gene].to_numpy(float) / g["library_size"].to_numpy(float) * 1e6 + 1)
            expression[gene] = logcpm
        scored, detail = score_modules_from_expression(expression, modules)
        scored = scored.rename(
            columns={
                "AHR_core": "A_AHR_core",
                "endothelial_activation": "A_endothelial_activation",
                "metabolic_ER_stress_reprogramming": "A_metabolic_ER_stress_reprogramming",
            }
        )
        scored["Module_A"] = scored[
            [
                "A_AHR_core",
                "A_endothelial_activation",
                "A_metabolic_ER_stress_reprogramming",
            ]
        ].mean(axis=1)
        scored.insert(0, "sample_key", g["sample_key"].to_numpy())
        scored.insert(1, "donor_id", g["donor_id"].to_numpy())
        scored.insert(2, "lineage", lineage)
        featured = g[
            ["disease", "disease_label", "age", "sex", "sex_male", "n_nuclei", "library_size"]
        ].reset_index(drop=True)
        scored = pd.concat([scored, featured], axis=1)
        score_parts.append(scored)
        availability[lineage] = detail
    scores = pd.concat(score_parts, ignore_index=True)

    locked_scores = pd.read_csv(
        PROJECT / "results/celltype_module_v1/module_scores_strict_v1.csv"
    )
    locked_cols = [
        "sample_key",
        "Module_A",
    ]
    locked = locked_scores[locked_cols].rename(
        columns={"Module_A": "Module_A_locked"}
    )
    scores = scores.merge(locked, on="sample_key", how="left", validate="one_to_one")
    locked_rows = scores.loc[
        scores["lineage"].isin(["Endothelial", "Fibroblast/stromal"])
        & scores["Module_A_locked"].notna()
    ]
    max_locked_difference = float(
        np.max(
            np.abs(
                locked_rows["Module_A"].to_numpy()
                - locked_rows["Module_A_locked"].to_numpy()
            )
        )
    )
    if max_locked_difference > 1e-10:
        raise RuntimeError(
            f"Extension component recomputation differs from locked scores: {max_locked_difference}"
        )

    outcome_names = [
        "A_AHR_core",
        "A_endothelial_activation",
        "A_metabolic_ER_stress_reprogramming",
        "Module_A",
        "generic_inflammation",
        "generic_ECM_EMT",
        "endothelial_content_proxy",
    ]
    effect_rows = []
    for lineage in ["Endothelial", "Fibroblast/stromal", "RTEC/PCT"]:
        g = scores.loc[scores["lineage"] == lineage]
        pvals = {}
        pending = []
        for outcome in outcome_names:
            e = standardized_effect(
                g.loc[g["disease"] == 1, outcome],
                g.loc[g["disease"] == 0, outcome],
                outcome,
            )
            pending.append(e)
            if e.get("estimable"):
                pvals[outcome] = e["welch_p_two_sided"]
        qvals = bh(pvals)
        for e in pending:
            e["lineage"] = lineage
            e["bh_q_within_lineage"] = qvals.get(e["outcome"])
            effect_rows.append(e)
    effects = pd.DataFrame(effect_rows)

    # Within-donor paired module differences test whether component shifts differ
    # from each other in the endothelial compartment.
    endo = scores.loc[scores["lineage"] == "Endothelial"].copy()
    contrasts = [
        ("activation_minus_AHR", "A_endothelial_activation", "A_AHR_core"),
        (
            "activation_minus_metabolic",
            "A_endothelial_activation",
            "A_metabolic_ER_stress_reprogramming",
        ),
        ("AHR_minus_metabolic", "A_AHR_core", "A_metabolic_ER_stress_reprogramming"),
    ]
    dec_rows = []
    pvals = {}
    for label, left, right in contrasts:
        endo[label] = endo[left] - endo[right]
        e = standardized_effect(
            endo.loc[endo["disease"] == 1, label],
            endo.loc[endo["disease"] == 0, label],
            label,
        )
        e["interpretation"] = f"disease-minus-control shift in ({left} - {right})"
        dec_rows.append(e)
        pvals[label] = e["welch_p_two_sided"]
    qvals = bh(pvals)
    for e in dec_rows:
        e["bh_q_across_three_contrasts"] = qvals[e["outcome"]]
    decoupling = pd.DataFrame(dec_rows)
    return (
        scores,
        effects,
        decoupling,
        {
            "missing_or_ambiguous_locked_or_control_genes": missing_or_ambiguous,
            "component_recomputation_max_abs_difference_vs_locked": max_locked_difference,
            "availability_by_lineage": availability,
            "lineage_nuclei": counts.to_dict(orient="records"),
            "eligible": eligible[["donor_id", "lineage", "n_nuclei"]].to_dict(
                orient="records"
            ),
        },
    )


def bulk_platform_context(
    context_id: str,
    cohort: str,
    tissue: str,
    series: Path,
    annotation: Path,
    annotation_mode: str,
    entrez_map: dict[str, str] | None,
    modules: dict[str, list[str]],
):
    target_symbols = set(g for genes in modules.values() for g in genes)
    probe_map = read_platform_annotation(annotation, annotation_mode, entrez_map)
    target_probes = {
        p for p, symbols in probe_map.items() if symbols[0] in target_symbols
    }
    titles, geos, values = read_series_targets(series, target_probes)
    selected, selection_info = collapse_target_genes(
        values, probe_map, target_symbols
    )
    titles_meta, _, chars = read_series_metadata(series)
    groups = []
    for i, title in enumerate(titles_meta):
        if cohort in {"GSE30528", "GSE30529"}:
            ch = get_char_map(i, chars)
            state = ch.get("disease state", "").lower()
            groups.append(
                "DKD"
                if state.startswith("diabetic")
                else "Control"
                if state == "control"
                else "Exclude"
            )
        else:
            upper = title.upper()
            if "-DN" in upper:
                groups.append("DKD")
            elif "-LD" in upper or "-TN" in upper:
                groups.append("Control")
            else:
                ch = get_char_map(i, chars)
                if "tumor nephrectomy" in ch.get("diagnosis", "").lower():
                    groups.append("Control")
                else:
                    groups.append("Exclude")
    keep = np.asarray([g in {"DKD", "Control"} for g in groups])
    if keep.sum() < 6:
        raise RuntimeError(f"Too few eligible samples for {context_id}")
    expression = {
        symbol: rec["values_all_samples"][keep] for symbol, rec in selected.items()
    }
    score, detail = score_modules_from_expression(expression, modules)
    components = [
        "AHR_core",
        "endothelial_activation",
        "metabolic_ER_stress_reprogramming",
    ]
    score["Module_A"] = score[components].mean(axis=1)
    sample = pd.DataFrame(
        {
            "context_id": context_id,
            "cohort": cohort,
            "tissue": tissue,
            "sample_id": np.asarray(titles)[keep],
            "group": np.asarray(groups)[keep],
            "score_index": np.flatnonzero(keep),
        }
    )
    samples = pd.concat([sample, score], axis=1)
    return samples, {
        "platform_probe_map_size": len(probe_map),
        "target_probes_read": len(values),
        "selection": selection_info,
        "module_gene_details": detail,
    }


def bulk_gse142025(modules: dict[str, list[str]]):
    target_symbols = set(g for genes in modules.values() for g in genes)
    files = sorted(
        (DATA_ROOT / "processed/GSE142025").glob("*.txt.gz")
    )
    by_symbol: dict[str, dict[str, float]] = {s: {} for s in target_symbols}
    duplicates: dict[str, list[str]] = {}
    sample_ids, groups = [], []
    for path in files:
        sample = path.name.split("_", 1)[1].replace(".txt.gz", "")
        group = (
            "Advanced_DKD"
            if sample.startswith("A")
            else "Early_DKD"
            if sample.startswith("B")
            else "Control"
        )
        sample_ids.append(sample)
        groups.append(group)
        seen = {}
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            fh.readline()
            for line in fh:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 2 or fields[0] not in target_symbols:
                    continue
                try:
                    value = float(fields[1])
                except ValueError:
                    continue
                if np.isfinite(value):
                    seen.setdefault(fields[0], []).append(value)
        for symbol, vals in seen.items():
            if len(vals) == 1:
                by_symbol[symbol][sample] = vals[0]
            elif len(vals) > 1:
                duplicates.setdefault(symbol, []).append(sample)
    usable_symbols = sorted(
        s for s, vals in by_symbol.items() if len(vals) == len(sample_ids)
    )
    expression = {
        s: np.asarray([by_symbol[s][sample] for sample in sample_ids], dtype=float)
        for s in usable_symbols
    }
    score, detail = score_modules_from_expression(expression, modules)
    score["Module_A"] = score[
        [
            "AHR_core",
            "endothelial_activation",
            "metabolic_ER_stress_reprogramming",
        ]
    ].mean(axis=1)
    samples = pd.DataFrame(
        {
            "context_id": "GSE142025_whole_kidney",
            "cohort": "GSE142025",
            "tissue": "whole_kidney",
            "sample_id": sample_ids,
            "group": groups,
            "score_index": np.arange(len(sample_ids)),
        }
    )
    samples = pd.concat([samples, score], axis=1)
    return samples, {
        "input_files": len(files),
        "missing_symbols": sorted(target_symbols - set(by_symbol)),
        "incomplete_symbols": sorted(
            s for s, vals in by_symbol.items() if len(vals) != len(sample_ids)
        ),
        "duplicate_symbol_samples": duplicates,
        "module_gene_details": detail,
    }


def bulk_effects_for_context(
    samples: pd.DataFrame,
    modules: list[str],
    context_id: str,
    cohort: str,
    tissue: str,
    case_label: str,
    control_label: str = "Control",
):
    case = samples.loc[samples["group"] == case_label]
    control = samples.loc[samples["group"] == control_label]
    rows = []
    pvals = {}
    for module in modules:
        e = standardized_effect(case[module], control[module], module)
        e.update(
            {
                "context_id": context_id,
                "cohort": cohort,
                "tissue": tissue,
                "case_label": case_label,
                "control_label": control_label,
            }
        )
        rows.append(e)
        if e.get("estimable"):
            pvals[module] = e["welch_p_two_sided"]
    qvals = bh(pvals)
    for e in rows:
        e["bh_q_across_modules_within_context"] = qvals.get(e["outcome"])
    return rows


def main():
    if sha256(LOCK_PROTOCOL) != LOCK_SHA:
        raise RuntimeError("Locked protocol hash mismatch")
    if sha256(EXT_PROTOCOL) != EXT_SHA:
        raise RuntimeError("Extension protocol hash mismatch")
    OUT.mkdir(parents=True, exist_ok=True)
    lock = json.loads(LOCK_PROTOCOL.read_text(encoding="utf-8"))
    gmt = read_gmt(
        GMT,
        {
            "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
            "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
        },
    )
    modules, overlap = module_gene_sets(lock, gmt)

    sn_scores, sn_effects, sn_decoupling, sn_details = analyze_snrna(
        lock, modules
    )

    entrez_map = load_ncbi_entrez_map(NCBI_INFO)
    raw = DATA_ROOT / "raw"
    platform_specs = [
        (
            "GSE30528_glomerulus_GPL571",
            "GSE30528",
            "glomerulus",
            raw / "GSE30528/GSE30528_series_matrix.txt.gz",
            raw / "GPL571/GPL571.annot.gz",
            "symbol_col2",
        ),
        (
            "GSE30529_tubule_GPL571",
            "GSE30529",
            "tubule",
            raw / "GSE30529/GSE30529_series_matrix.txt.gz",
            raw / "GPL571/GPL571.annot.gz",
            "symbol_col2",
        ),
        (
            "GSE104948_glomerulus_GPL22945",
            "GSE104948",
            "glomerulus",
            raw / "GSE104948/GSE104948-GPL22945_series_matrix.txt.gz",
            raw / "GPL22945/GPL22945_family.soft.gz",
            "symbol_named",
        ),
        (
            "GSE104948_glomerulus_GPL24120",
            "GSE104948",
            "glomerulus",
            raw / "GSE104948/GSE104948-GPL24120_series_matrix.txt.gz",
            raw / "GPL24120/GPL24120_family.soft.gz",
            "entrez",
        ),
        (
            "GSE104954_tubule_GPL22945",
            "GSE104954",
            "tubule",
            raw / "GSE104954/GSE104954-GPL22945_series_matrix.txt.gz",
            raw / "GPL22945/GPL22945_family.soft.gz",
            "symbol_named",
        ),
        (
            "GSE104954_tubule_GPL24120",
            "GSE104954",
            "tubule",
            raw / "GSE104954/GSE104954-GPL24120_series_matrix.txt.gz",
            raw / "GPL24120/GPL24120_family.soft.gz",
            "entrez",
        ),
    ]
    bulk_parts, bulk_details, effect_rows = [], {}, []
    bulk_modules = [
        "AHR_core",
        "endothelial_activation",
        "metabolic_ER_stress_reprogramming",
        "Module_A",
        "generic_inflammation",
        "generic_ECM_EMT",
        "endothelial_content_proxy",
    ]
    for context_id, cohort, tissue, series, annotation, mode in platform_specs:
        samples, detail = bulk_platform_context(
            context_id,
            cohort,
            tissue,
            series,
            annotation,
            mode,
            entrez_map,
            modules,
        )
        bulk_parts.append(samples)
        bulk_details[context_id] = detail
        effect_rows.extend(
            bulk_effects_for_context(
                samples, bulk_modules, context_id, cohort, tissue, "DKD"
            )
        )

    gse142_samples, gse142_detail = bulk_gse142025(modules)
    bulk_parts.append(gse142_samples)
    bulk_details["GSE142025_whole_kidney"] = gse142_detail
    effect_rows.extend(
        bulk_effects_for_context(
            gse142_samples,
            bulk_modules,
            "GSE142025_whole_kidney",
            "GSE142025",
            "whole_kidney",
            "Advanced_DKD",
        )
    )
    effect_rows.extend(
        bulk_effects_for_context(
            gse142_samples,
            bulk_modules,
            "GSE142025_whole_kidney",
            "GSE142025",
            "whole_kidney",
            "Early_DKD",
        )
    )
    bulk_scores = pd.concat(bulk_parts, ignore_index=True)
    bulk_effects = pd.DataFrame(effect_rows)

    # Descriptive platform-aware summaries, not confirmatory meta-analysis.
    primary = bulk_effects.loc[
        (bulk_effects["case_label"].isin(["DKD", "Advanced_DKD"]))
    ].copy()
    meta_rows = []
    groups = [
        (
            "glomerular_sources",
            primary.loc[primary["tissue"] == "glomerulus"],
        ),
        (
            "tubular_sources",
            primary.loc[primary["tissue"] == "tubule"],
        ),
        (
            "advanced_DKD_primary_contexts",
            primary.loc[
                (
                    (primary["tissue"] == "glomerulus")
                    | (primary["tissue"] == "whole_kidney")
                )
                & primary["case_label"].isin(["DKD", "Advanced_DKD"])
            ],
        ),
    ]
    for group_id, df in groups:
        for module in bulk_modules:
            recs = df.loc[df["outcome"] == module].to_dict(orient="records")
            summary = random_effects(recs)
            summary.update({"group_id": group_id, "module": module})
            meta_rows.append(summary)
    bulk_meta = pd.DataFrame(meta_rows)

    sn_scores.to_csv(OUT / "snrna_component_and_control_scores_v1.csv", index=False)
    sn_effects.to_csv(OUT / "snrna_component_effects_v1.csv", index=False)
    sn_decoupling.to_csv(OUT / "snrna_endothelial_decoupling_contrasts_v1.csv", index=False)
    bulk_scores.to_csv(OUT / "bulk_module_scores_v1.csv", index=False)
    bulk_effects.to_csv(OUT / "bulk_effect_sizes_v1.csv", index=False)
    bulk_meta.to_csv(OUT / "bulk_descriptive_meta_v1.csv", index=False)

    glomerular_positive = {}
    for module in ["AHR_core", "endothelial_activation", "metabolic_ER_stress_reprogramming"]:
        sub = primary.loc[
            (primary["tissue"] == "glomerulus") & (primary["outcome"] == module)
        ]
        glomerular_positive[module] = sub[
            ["context_id", "difference_disease_minus_control", "cohen_d", "cohen_d_ci95"]
        ].to_dict(orient="records")
    source_patterns = {}
    for source_id, source_df in [
        (
            "GSE30528_glomerulus",
            primary.loc[primary["context_id"] == "GSE30528_glomerulus_GPL571"],
        ),
        (
            "GSE104948_glomerulus_GPL22945",
            primary.loc[
                primary["context_id"] == "GSE104948_glomerulus_GPL22945"
            ],
        ),
        (
            "GSE104948_glomerulus_GPL24120",
            primary.loc[
                primary["context_id"] == "GSE104948_glomerulus_GPL24120"
            ],
        ),
        (
            "GSE142025_advanced_whole_kidney",
            primary.loc[primary["context_id"] == "GSE142025_whole_kidney"],
        ),
    ]:
        d = source_df.set_index("outcome")["difference_disease_minus_control"].to_dict()
        pattern = (
            d.get("endothelial_activation", np.nan) > 0
            and d.get("AHR_core", np.nan) < 0
            and d.get("metabolic_ER_stress_reprogramming", np.nan) < 0
        )
        source_patterns[source_id] = {
            "differences": {
                k: d.get(k)
                for k in [
                    "AHR_core",
                    "endothelial_activation",
                    "metabolic_ER_stress_reprogramming",
                ]
            },
            "decoupling_sign_pattern": bool(pattern),
        }
    pattern_count = sum(v["decoupling_sign_pattern"] for v in source_patterns.values())

    results = {
        "analysis_id": "MODULE_DECOUPLING_EXTENSION_20261216_v1",
        "status": "exploratory_extension_after_locked_composite_result",
        "protocol_hashes": {
            "locked": {"path": str(LOCK_PROTOCOL), "sha256": LOCK_SHA},
            "extension": {"path": str(EXT_PROTOCOL), "sha256": EXT_SHA},
        },
        "modules": modules,
        "msigdb_overlap_removed_from_generic_controls": overlap,
        "snrna": {
            **sn_details,
            "effects": sn_effects.to_dict(orient="records"),
            "endothelial_decoupling_contrasts": sn_decoupling.to_dict(
                orient="records"
            ),
        },
        "bulk": {
            "platform_and_processing_details": bulk_details,
            "effects": bulk_effects.to_dict(orient="records"),
            "descriptive_meta": bulk_meta.to_dict(orient="records"),
            "glomerular_source_effects": glomerular_positive,
            "four_source_sign_patterns": source_patterns,
            "four_source_pattern_count": int(pattern_count),
            "interpretive_boundary": "Bulk signals are tissue-level context only; they cannot establish endothelial specificity or a chronic IS exposure effect.",
        },
    }
    (OUT / "decoupling_results_v1.json").write_text(
        json.dumps(jsonable(results), ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "output": str(OUT),
                "snrna_endothelial_effects": sn_effects.loc[
                    sn_effects["lineage"] == "Endothelial",
                    [
                        "outcome",
                        "difference_disease_minus_control",
                        "cohen_d",
                        "cohen_d_ci95",
                        "welch_p_two_sided",
                    ],
                ].to_dict(orient="records"),
                "snrna_endothelial_contrasts": sn_decoupling[
                    [
                        "outcome",
                        "difference_disease_minus_control",
                        "cohen_d",
                        "cohen_d_ci95",
                        "welch_p_two_sided",
                        "bh_q_across_three_contrasts",
                    ]
                ].to_dict(orient="records"),
                "bulk_primary_submodules": primary.loc[
                    primary["outcome"].isin(
                        [
                            "AHR_core",
                            "endothelial_activation",
                            "metabolic_ER_stress_reprogramming",
                        ]
                    ),
                    [
                        "context_id",
                        "outcome",
                        "difference_disease_minus_control",
                        "cohen_d",
                        "cohen_d_ci95",
                    ],
                ].to_dict(orient="records"),
                "four_source_pattern_count": int(pattern_count),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
