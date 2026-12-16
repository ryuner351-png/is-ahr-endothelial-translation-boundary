#!/usr/bin/env python3
"""Score frozen M0/M1 modules in the two heart-failure development bulk cohorts."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm

from analyze_module_decoupling_v1 import random_effects, standardized_effect


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DATA = PROJECT / "data"
FREEZE = PROJECT / "protocol/m0_m1_freeze_v1.json"
FREEZE_SHA = "844cbedf97bd05a4569baf9455f864452cfdc8422e3f872acbc11b12ef12e740"
GMT = DATA / "raw/MSigDB/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"
OUT = PROJECT / "results/m0_development_bulk_v1"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_gmt(path: Path, wanted: set[str]) -> dict[str, list[str]]:
    out = {}
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] in wanted:
                out[p[0]] = p[2:]
    return out


def parse_heart_series_metadata(path: Path) -> pd.DataFrame:
    titles, age, sex, status = [], [], [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                if not vals:
                    continue
                key = vals[0].split(":", 1)[0].strip().lower()
                if key == "age":
                    age = [float(x.split(":", 1)[1]) for x in vals]
                elif key in {"sex", "gender"}:
                    sex = [x.split(":", 1)[1].strip().lower() for x in vals]
                elif "disease" in key:
                    status = [x.split(":", 1)[1].strip() for x in vals]
            elif line.startswith('"ID_REF"'):
                break
    if not titles:
        raise RuntimeError(f"No sample titles in {path}")
    out = pd.DataFrame({"sample_id": titles})
    if len(sex) == len(titles):
        out["sex"] = sex
        out["sex_male"] = out["sex"].map(
            {"male": 1.0, "m": 1.0, "female": 0.0, "f": 0.0}
        )
    if len(age) == len(titles):
        out["age"] = age
    if len(status) == len(titles):
        out["disease_status_raw"] = status
    return out


def score_matrix(
    expression: dict[str, np.ndarray],
    modules: dict[str, list[str]],
):
    n = len(next(iter(expression.values())))
    scores = pd.DataFrame(index=np.arange(n))
    details = {}
    for name, genes in modules.items():
        available, rows = [], []
        for gene in genes:
            if gene not in expression:
                continue
            arr = np.asarray(expression[gene], dtype=float)
            sd = np.std(arr, ddof=1)
            if not np.isfinite(sd) or sd <= 0:
                continue
            available.append(gene)
            rows.append((arr - np.mean(arr)) / sd)
        if rows:
            scores[name] = np.mean(np.vstack(rows), axis=0)
        else:
            scores[name] = np.nan
        details[name] = {
            "prespecified_genes": len(genes),
            "available_genes": available,
            "unavailable_or_constant": sorted(set(genes) - set(available)),
        }
    scores["M0_M1_equal_composite"] = scores[
        ["M0_AHR_core", "M1_endothelial_activation"]
    ].mean(axis=1)
    return scores, details


def load_gse116250(target_symbols: set[str], gmt_sets):
    rpkm = DATA / "raw/GSE116250/GSE116250_rpkm.txt.gz"
    series = DATA / "raw/GSE116250/GSE116250_series_matrix.txt.gz"
    selected = {}
    duplicates = {}
    with gzip.open(rpkm, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        samples = header[2:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 + len(samples):
                continue
            symbol = parts[1]
            if symbol not in target_symbols:
                continue
            arr = np.asarray([float(x) for x in parts[2 : 2 + len(samples)]], dtype=float)
            if symbol in selected:
                duplicates.setdefault(symbol, 1)
                duplicates[symbol] += 1
                if np.mean(arr) > np.mean(selected[symbol]):
                    selected[symbol] = arr
            else:
                selected[symbol] = arr
    expression = {g: np.log2(np.maximum(a, 0) + 1) for g, a in selected.items()}
    meta = parse_heart_series_metadata(series).set_index("sample_id")
    sample_meta = meta.loc[samples].reset_index()
    group = np.where(
        sample_meta["sample_id"].str.startswith("NF"),
        "NF",
        np.where(sample_meta["sample_id"].str.startswith("DCM"), "DCM", "ICM"),
    )
    sample_meta["group"] = group
    sample_meta["HF"] = (sample_meta["group"] != "NF").astype(int)
    return samples, expression, sample_meta, {
        "input": str(rpkm),
        "sha256": sha256(rpkm),
        "selected_genes": len(selected),
        "duplicate_symbols_resolved_by_highest_mean_RPKM": duplicates,
        "transform": "log2(RPKM + 1)",
    }


def load_gse57338(target_symbols: set[str], gmt_sets):
    series = DATA / "raw/GSE57338/GSE57338_series_matrix.txt.gz"
    gpl = DATA / "raw/GPL11532/GPL11532.annot.gz"
    # Reuse the validated platform parser from the earlier locked analysis.
    scripts = PROJECT / "scripts"
    if str(scripts) not in sys.path:
        sys.path.insert(0, str(scripts))
    import analyze_gate_A_IS as base

    probe_map = base.read_platform(gpl)
    target_probes = {
        probe
        for probe, symbols in probe_map.items()
        if symbols and symbols[0] in target_symbols
    }
    titles, geos = [], []
    values = {}
    in_table = False
    with gzip.open(series, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                geos = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith('"ID_REF"'):
                in_table = True
                continue
            elif in_table:
                if line.startswith("!"):
                    break
                fields = line.rstrip("\r\n").split("\t")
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
        raise RuntimeError("No target probes read from GSE57338")
    by_gene: dict[str, list[np.ndarray]] = {}
    for probe, arr in values.items():
        symbol = probe_map[probe][0]
        by_gene.setdefault(symbol, []).append(arr)
    expression = {
        symbol: np.mean(np.vstack(arrays), axis=0) for symbol, arrays in by_gene.items()
    }
    meta_all = parse_heart_series_metadata(series)
    # Parse status separately because series matrix stores diagnoses as a text feature.
    status = []
    with gzip.open(series, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                if vals and vals[0].lower().startswith("disease status:"):
                    status = [x.split(":", 1)[1].strip() for x in vals]
                    break
    if len(status) != len(titles):
        raise RuntimeError("GSE57338 disease status length mismatch")
    low = pd.Series(status).str.lower()
    meta_all["group"] = np.where(
        low.str.startswith("non-failing"),
        "NF",
        np.where(low.str.contains("dilated"), "DCM", "ICM"),
    )
    meta_all["HF"] = (meta_all["group"] != "NF").astype(int)
    return titles, expression, meta_all, {
        "input": str(series),
        "sha256": sha256(series),
        "annotation": str(gpl),
        "annotation_sha256": sha256(gpl),
        "target_probes_read": len(values),
        "selected_genes": len(expression),
        "probe_collapse": "equal mean across unambiguous platform-matched probes",
        "scale": "provided normalized log-scale expression",
    }


def effect_rows(scores, metadata, cohort):
    rows = []
    masks = [("HF_vs_NF", metadata["HF"].to_numpy() == 1, metadata["HF"].to_numpy() == 0)]
    if cohort == "GSE57338":
        masks += [
            ("DCM_vs_NF", metadata["group"].to_numpy() == "DCM", metadata["group"].to_numpy() == "NF"),
            ("ICM_vs_NF", metadata["group"].to_numpy() == "ICM", metadata["group"].to_numpy() == "NF"),
        ]
    outcomes = [
        "M0_AHR_core",
        "M1_endothelial_activation",
        "M0_M1_equal_composite",
        "generic_inflammation",
        "generic_ECM_EMT",
        "endothelial_content_proxy",
    ]
    for contrast, case_mask, ctrl_mask in masks:
        for outcome in outcomes:
            e = standardized_effect(
                scores.loc[case_mask, outcome],
                scores.loc[ctrl_mask, outcome],
                outcome,
            )
            e.update({"cohort": cohort, "contrast": contrast})
            rows.append(e)
    return rows


def adjusted_effect(scores, metadata, outcome):
    frame = pd.DataFrame(
        {
            "score_z": (
                scores[outcome].to_numpy(float) - scores[outcome].mean()
            )
            / scores[outcome].std(ddof=1),
            "HF": metadata["HF"].to_numpy(float),
            "age": pd.to_numeric(metadata.get("age"), errors="coerce").to_numpy(float),
            "sex_male": pd.to_numeric(metadata.get("sex_male"), errors="coerce").to_numpy(float),
        }
    ).dropna()
    X = sm.add_constant(frame[["HF", "age", "sex_male"]])
    fit = sm.OLS(frame["score_z"], X).fit()
    ci = fit.conf_int().loc["HF"]
    return {
        "outcome": outcome,
        "n": int(len(frame)),
        "adjusted_HF_beta_standardized_outcome": float(fit.params["HF"]),
        "se": float(fit.bse["HF"]),
        "t": float(fit.tvalues["HF"]),
        "p_two_sided": float(fit.pvalues["HF"]),
        "ci95": [float(ci.iloc[0]), float(ci.iloc[1])],
        "model": "z(outcome) ~ HF + age + sex_male",
    }


def generic_independent_variance(scores):
    controls = ["generic_inflammation", "generic_ECM_EMT", "endothelial_content_proxy"]
    out = {}
    for outcome in [
        "M0_AHR_core",
        "M1_endothelial_activation",
        "M0_M1_equal_composite",
    ]:
        X = sm.add_constant(scores[controls].to_numpy(float))
        y = scores[outcome].to_numpy(float)
        fit = sm.OLS(y, X).fit()
        out[outcome] = {
            "r2_explained_by_three_generic_controls": float(fit.rsquared),
            "independent_variance_fraction": float(1.0 - fit.rsquared),
            "independent_variance_percent": float((1.0 - fit.rsquared) * 100),
        }
    return out


def main():
    if sha256(FREEZE) != FREEZE_SHA:
        raise RuntimeError("Frozen M0/M1 hash mismatch")
    freeze = json.loads(FREEZE.read_text(encoding="utf-8"))
    gmt = read_gmt(
        GMT,
        {
            "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
            "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
        },
    )
    m0 = freeze["M0_AHR_core"]["genes"]
    m1 = freeze["M1_endothelial_activation"]["genes"]
    m0m1 = set(m0 + m1)
    modules = {
        "M0_AHR_core": m0,
        "M1_endothelial_activation": m1,
        "generic_inflammation": [
            g for g in gmt["HALLMARK_TNFA_SIGNALING_VIA_NFKB"] if g not in m0m1
        ],
        "generic_ECM_EMT": [
            g
            for g in gmt["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
            if g not in m0m1
        ],
        "endothelial_content_proxy": freeze["locked_controls"][
            "endothelial_content_proxy"
        ],
    }
    target_symbols = set(g for genes in modules.values() for g in genes)

    samples116, expr116, meta116, info116 = load_gse116250(target_symbols, gmt)
    scores116, details116 = score_matrix(expr116, modules)
    scores116.insert(0, "cohort", "GSE116250")
    scores116["sample_id"] = samples116
    scores116 = pd.concat(
        [scores116, meta116.drop(columns=["sample_id"]).reset_index(drop=True)], axis=1
    )

    samples573, expr573, meta573, info573 = load_gse57338(target_symbols, gmt)
    scores573, details573 = score_matrix(expr573, modules)
    scores573.insert(0, "cohort", "GSE57338")
    scores573["sample_id"] = samples573
    scores573 = pd.concat(
        [scores573, meta573.drop(columns=["sample_id"]).reset_index(drop=True)], axis=1
    )

    effects = pd.DataFrame(
        effect_rows(scores116, meta116, "GSE116250")
        + effect_rows(scores573, meta573, "GSE57338")
    )
    # Descriptive meta-analysis for HF vs NF only.
    meta_rows = []
    for outcome in [
        "M0_AHR_core",
        "M1_endothelial_activation",
        "M0_M1_equal_composite",
        "generic_inflammation",
        "generic_ECM_EMT",
        "endothelial_content_proxy",
    ]:
        recs = effects.loc[
            (effects["contrast"] == "HF_vs_NF") & (effects["outcome"] == outcome)
        ].to_dict(orient="records")
        m = random_effects(recs)
        if m.get("estimable"):
            z = m["random_effects_d"] / m["se"]
            m["p_two_sided"] = float(2 * st.norm.sf(abs(z)))
        m.update({"outcome": outcome})
        meta_rows.append(m)
    meta = pd.DataFrame(meta_rows)

    adjusted = []
    for cohort, scores, metadata in [
        ("GSE116250", scores116, meta116),
        ("GSE57338", scores573, meta573),
    ]:
        for outcome in [
            "M0_AHR_core",
            "M1_endothelial_activation",
            "M0_M1_equal_composite",
        ]:
            r = adjusted_effect(scores, metadata, outcome)
            r["cohort"] = cohort
            adjusted.append(r)
    adjusted = pd.DataFrame(adjusted)

    generic_var = {
        "GSE116250": generic_independent_variance(scores116),
        "GSE57338": generic_independent_variance(scores573),
    }
    m0_meta = meta.set_index("outcome").loc["M0_AHR_core"].to_dict()
    m0_dirs = (
        effects.loc[
            (effects["contrast"] == "HF_vs_NF") & (effects["outcome"] == "M0_AHR_core")
        ]
        .set_index("cohort")["difference_disease_minus_control"]
        .to_dict()
    )
    gate2_requirements = {
        "M0_positive_in_both_cohorts": bool(
            m0_dirs.get("GSE116250", np.nan) > 0
            and m0_dirs.get("GSE57338", np.nan) > 0
        ),
        "meta_d_at_least_0_30": bool(
            m0_meta.get("estimable") and m0_meta["random_effects_d"] >= 0.30
        ),
        "meta_ci_excludes_zero": bool(
            m0_meta.get("estimable") and m0_meta["ci95"][0] > 0
        ),
        "meta_p_lt_0_05": bool(m0_meta.get("estimable") and m0_meta["p_two_sided"] < 0.05),
        "I2_le_50_percent": bool(
            m0_meta.get("estimable") and m0_meta["I2_percent"] <= 50
        ),
        "independent_variance_at_least_25pct_both": bool(
            generic_var["GSE116250"]["M0_AHR_core"]["independent_variance_percent"] >= 25
            and generic_var["GSE57338"]["M0_AHR_core"]["independent_variance_percent"] >= 25
        ),
    }
    gate2_pass = all(gate2_requirements.values())

    OUT.mkdir(parents=True, exist_ok=True)
    pd.concat([scores116, scores573], ignore_index=True).to_csv(
        OUT / "development_sample_scores_v1.csv", index=False
    )
    effects.to_csv(OUT / "development_effect_sizes_v1.csv", index=False)
    meta.to_csv(OUT / "development_meta_v1.csv", index=False)
    adjusted.to_csv(OUT / "development_age_sex_adjusted_v1.csv", index=False)
    result = {
        "analysis_id": "M0_M1_development_bulk_v1",
        "freeze_protocol": str(FREEZE),
        "freeze_sha256": FREEZE_SHA,
        "inputs": {"GSE116250": info116, "GSE57338": info573},
        "module_availability": {
            "GSE116250": details116,
            "GSE57338": details573,
        },
        "effects": effects.to_dict(orient="records"),
        "random_effects_HF_vs_NF": meta.to_dict(orient="records"),
        "age_sex_adjusted": adjusted.to_dict(orient="records"),
        "generic_control_independent_variance": generic_var,
        "gate2_M0_primary_requirements": gate2_requirements,
        "gate2_M0_primary_pass": bool(gate2_pass),
        "interpretive_rule": "M0_AHR_core is the primary endpoint. M1_endothelial_activation is a prespecified secondary axis and cannot rescue a failed M0 gate.",
        "independent_validation_not_opened": True,
    }
    (OUT / "development_results_v1.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "M0_effects": effects.loc[
                    effects["outcome"] == "M0_AHR_core",
                    [
                        "cohort",
                        "contrast",
                        "difference_disease_minus_control",
                        "cohen_d",
                        "cohen_d_ci95",
                        "welch_p_two_sided",
                    ],
                ].to_dict(orient="records"),
                "M1_HF_effects": effects.loc[
                    (effects["outcome"] == "M1_endothelial_activation")
                    & (effects["contrast"] == "HF_vs_NF"),
                    [
                        "cohort",
                        "difference_disease_minus_control",
                        "cohen_d",
                        "cohen_d_ci95",
                        "welch_p_two_sided",
                    ],
                ].to_dict(orient="records"),
                "M0_meta": m0_meta,
                "M1_meta": meta.set_index("outcome").loc["M1_endothelial_activation"].to_dict(),
                "generic_independent_variance": generic_var,
                "gate2_requirements": gate2_requirements,
                "gate2_pass": bool(gate2_pass),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
