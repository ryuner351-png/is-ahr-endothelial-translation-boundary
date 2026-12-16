#!/usr/bin/env python3
"""Single unlocked validation test of post-development DCM-specific AHR suppression."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_m0_development_bulk_v1 import (
    adjusted_effect,
    generic_independent_variance,
    read_gmt,
    score_matrix,
)
from analyze_module_decoupling_v1 import bh, standardized_effect


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
DATA = PROJECT / "data"
FREEZE = PROJECT / "protocol/m0_m1_freeze_v1.json"
FREEZE_SHA = "844cbedf97bd05a4569baf9455f864452cfdc8422e3f872acbc11b12ef12e740"
PROTOCOL = PROJECT / "protocol/dcm_ahr_suppression_validation_gate0_v1.md"
PROTOCOL_SHA = "01759b24ea8bff3164c065b7d9d20bf8699b258c4d16e23369154b53236e2649"
GMT = DATA / "raw/MSigDB/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"
OUT = PROJECT / "results/dcm_ahr_suppression_validation_v1"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def modules_from_freeze(freeze, gmt):
    m0 = freeze["M0_AHR_core"]["genes"]
    m1 = freeze["M1_endothelial_activation"]["genes"]
    overlap = set(m0 + m1)
    return {
        "M0_AHR_core": m0,
        "M1_endothelial_activation": m1,
        "generic_inflammation": [
            g for g in gmt["HALLMARK_TNFA_SIGNALING_VIA_NFKB"] if g not in overlap
        ],
        "generic_ECM_EMT": [
            g
            for g in gmt["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
            if g not in overlap
        ],
        "endothelial_content_proxy": freeze["locked_controls"][
            "endothelial_content_proxy"
        ],
    }


def load_gse55296(target_symbols):
    matrix_path = DATA / "raw/GSE55296/GSE55296_count_data.txt.gz"
    readme_path = DATA / "raw/GSE55296/GSE55296_processed_data_readme.txt"
    readme = pd.read_csv(readme_path, sep="\t")
    column_col = [c for c in readme.columns if c.startswith("column headers")][0]
    col_to_title = dict(zip(readme[column_col], readme["sample title"]))
    with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        all_columns = header[2:]
        columns = [c for c in all_columns if c in col_to_title]
        excluded_unmapped = [c for c in all_columns if c not in col_to_title]
        mapped_idx = [i for i, c in enumerate(all_columns) if c in col_to_title]
        if set(col_to_title) - set(columns):
            raise RuntimeError("GSE55296 readme references columns absent from matrix")
        selected = {}
        duplicates = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) != 2 + len(all_columns):
                continue
            symbol = parts[1]
            if symbol not in target_symbols:
                continue
            arr_all = np.asarray(
                [float(x) if x not in {"", "NA", "NaN"} else np.nan for x in parts[2:]],
                dtype=float,
            )
            arr = arr_all[mapped_idx]
            if symbol in selected:
                duplicates.setdefault(symbol, 1)
                duplicates[symbol] += 1
                selected[symbol] = np.vstack([selected[symbol], arr]).mean(axis=0)
            else:
                selected[symbol] = arr
    expression = {
        g: np.log2(np.maximum(a, 0) + 1.0) for g, a in selected.items()
    }
    rows = []
    for col in columns:
        title = col_to_title[col]
        group = (
            "DCM"
            if title.lower().startswith("dilated")
            else "ICM"
            if title.lower().startswith("ischemic")
            else "Control"
        )
        rows.append({"sample_id": title, "matrix_column": col, "group": group})
    metadata = pd.DataFrame(rows)
    return columns, expression, metadata, {
        "matrix": str(matrix_path),
        "matrix_sha256": sha256(matrix_path),
        "readme": str(readme_path),
        "readme_sha256": sha256(readme_path),
        "selected_genes": len(selected),
        "duplicate_symbols_averaged": duplicates,
        "excluded_unmapped_columns": excluded_unmapped,
        "locked_analysis_samples": len(columns),
        "scale": "public continuous normalized expression",
        "transform": "log2(max(value, 0) + 1)",
        "age_sex_available": False,
    }


def parse_gse161472_metadata(path: Path) -> pd.DataFrame:
    titles, chars = [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip().split("\t")[1:]])
            elif line.startswith('"ID_REF"'):
                break
    rows = []
    for i, title in enumerate(titles):
        rec = {"sample_id": title}
        for values in chars:
            if i >= len(values) or ":" not in values[i]:
                continue
            k, v = values[i].split(":", 1)
            rec[k.strip().lower()] = v.strip()
        rows.append(rec)
    out = pd.DataFrame(rows)
    return out


def load_gse161472(target_symbols):
    fpkm = DATA / "raw/GSE161472/GSE161472_FPKM.txt.gz"
    series = DATA / "raw/GSE161472/GSE161472_series_matrix.txt.gz"
    meta_all = parse_gse161472_metadata(series)
    meta = meta_all.loc[meta_all["sample_id"].str.endswith("_LV")].copy()
    meta["group"] = np.where(
        meta["disease state"].str.strip().eq("HFrEF"), "HFrEF", "NF"
    )
    meta["HF"] = (meta["group"] == "HFrEF").astype(int)
    meta["age"] = pd.to_numeric(meta["age"], errors="coerce")
    meta["sex_male"] = meta["gender"].str.lower().map({"male": 1.0, "female": 0.0})
    sample_ids = meta["sample_id"].tolist()
    with gzip.open(fpkm, "rt", encoding="utf-8", errors="replace") as fh:
        header = [x.strip('"') for x in fh.readline().rstrip("\r\n").split("\t")]
        if header[0] != "ID":
            raise RuntimeError("Unexpected GSE161472 FPKM header")
        sample_cols = header[1:]
        lv_idx = [sample_cols.index(s) for s in sample_ids]
        selected = {}
        duplicates = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            symbol = parts[0].strip('"')
            if symbol not in target_symbols or len(parts) != 1 + len(sample_cols):
                continue
            vals = np.asarray(
                [float(parts[1 + i]) if parts[1 + i] != "NA" else np.nan for i in lv_idx],
                dtype=float,
            )
            if symbol in selected:
                duplicates.setdefault(symbol, 1)
                duplicates[symbol] += 1
                # The public matrix should be unique for protein-coding targets.
                # Retain the row with most finite values, then highest mean.
                old = selected[symbol]
                if (np.isfinite(vals).sum(), np.nanmean(vals)) > (
                    np.isfinite(old).sum(),
                    np.nanmean(old),
                ):
                    selected[symbol] = vals
            else:
                selected[symbol] = vals
    expression = {
        g: np.log2(np.where(np.isfinite(a), np.maximum(a, 0) + 1.0, np.nan))
        for g, a in selected.items()
    }
    return sample_ids, expression, meta.reset_index(drop=True), {
        "matrix": str(fpkm),
        "matrix_sha256": sha256(fpkm),
        "series": str(series),
        "series_sha256": sha256(series),
        "selected_genes": len(selected),
        "duplicate_symbols": duplicates,
        "selected_samples": sample_ids,
        "transform": "log2(FPKM + 1)",
    }


def effect_set(scores, metadata, cohort, contrasts):
    outcomes = [
        "M0_AHR_core",
        "M1_endothelial_activation",
        "M0_M1_equal_composite",
        "generic_inflammation",
        "generic_ECM_EMT",
        "endothelial_content_proxy",
    ]
    rows = []
    groups = metadata["group"]
    for contrast, case_label, control_label in contrasts:
        for outcome in outcomes:
            e = standardized_effect(
                scores.loc[groups == case_label, outcome],
                scores.loc[groups == control_label, outcome],
                outcome,
            )
            e.update({"cohort": cohort, "contrast": contrast})
            rows.append(e)
    return rows


def main():
    if sha256(FREEZE) != FREEZE_SHA:
        raise RuntimeError("M0/M1 freeze hash mismatch")
    if sha256(PROTOCOL) != PROTOCOL_SHA:
        raise RuntimeError("DCM validation protocol hash mismatch")
    freeze = json.loads(FREEZE.read_text(encoding="utf-8"))
    gmt = read_gmt(
        GMT,
        {
            "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
            "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
        },
    )
    modules = modules_from_freeze(freeze, gmt)
    targets = set(g for genes in modules.values() for g in genes)

    cols55, expr55, meta55, info55 = load_gse55296(targets)
    scores55, detail55 = score_matrix(expr55, modules)
    scores55.insert(0, "cohort", "GSE55296")
    scores55["sample_id"] = meta55["sample_id"].to_numpy()
    scores55["group"] = meta55["group"].to_numpy()
    effect_rows = effect_set(
        scores55,
        meta55,
        "GSE55296",
        [
            ("DCM_vs_Control", "DCM", "Control"),
            ("DCM_vs_ICM", "DCM", "ICM"),
            ("ICM_vs_Control", "ICM", "Control"),
            ("HF_vs_Control", "HF", "Control"),
        ],
    )

    ids16, expr16, meta16, info16 = load_gse161472(targets)
    scores16, detail16 = score_matrix(expr16, modules)
    scores16.insert(0, "cohort", "GSE161472")
    scores16["sample_id"] = ids16
    scores16["group"] = meta16["group"].to_numpy()
    meta16["group"] = np.where(meta16["HF"].eq(1), "HFrEF", "NF")
    effect_rows += effect_set(
        scores16,
        meta16,
        "GSE161472",
        [("HFrEF_vs_NF", "HFrEF", "NF")],
    )
    effects = pd.DataFrame(effect_rows)

    # Holm across the two co-primary DCM contrasts in GSE55296.
    primary_effect_names = {}
    for contrast in ["DCM_vs_Control", "DCM_vs_ICM"]:
        row = effects.loc[
            (effects["cohort"] == "GSE55296")
            & (effects["contrast"] == contrast)
            & (effects["outcome"] == "M0_AHR_core")
        ].iloc[0]
        primary_effect_names[contrast] = row
    q = bh(
        {k: float(v["welch_p_two_sided"]) for k, v in primary_effect_names.items()}
    )
    for contrast, row in primary_effect_names.items():
        idx = row.name
        effects.loc[idx, "holm_q_two_DCM_contrasts"] = q[contrast]

    independent55 = generic_independent_variance(scores55)
    independent16 = generic_independent_variance(scores16)

    adjusted16 = []
    for outcome in [
        "M0_AHR_core",
        "M1_endothelial_activation",
        "M0_M1_equal_composite",
    ]:
        r = adjusted_effect(scores16, meta16, outcome)
        r["cohort"] = "GSE161472"
        adjusted16.append(r)
    adjusted16 = pd.DataFrame(adjusted16)

    criteria = {}
    for contrast, row in primary_effect_names.items():
        prefix = contrast.lower()
        criteria[f"{prefix}_negative_direction"] = bool(
            row["difference_disease_minus_control"] < 0
        )
        criteria[f"{prefix}_d_le_minus_0_30"] = bool(row["cohen_d"] <= -0.30)
        criteria[f"{prefix}_ci_excludes_zero"] = bool(
            row["cohen_d_ci95"][1] < 0
        )
        criteria[f"{prefix}_p_lt_0_05"] = bool(row["welch_p_two_sided"] < 0.05)
        criteria[f"{prefix}_holm_q_lt_0_05"] = bool(q[contrast] < 0.05)
    criteria["independent_variance_M0_ge_25pct"] = bool(
        independent55["M0_AHR_core"]["independent_variance_percent"] >= 25
    )
    ext_row = effects.loc[
        (effects["cohort"] == "GSE161472")
        & (effects["outcome"] == "M0_AHR_core")
    ].iloc[0]
    criteria["GSE161472_HFrEF_vs_NF_negative_direction"] = bool(
        ext_row["difference_disease_minus_control"] < 0
    )
    validation_pass = all(criteria.values())

    OUT.mkdir(parents=True, exist_ok=True)
    pd.concat([scores55, scores16], ignore_index=True).to_csv(
        OUT / "validation_sample_scores_v1.csv", index=False
    )
    effects.to_csv(OUT / "validation_effect_sizes_v1.csv", index=False)
    adjusted16.to_csv(OUT / "GSE161472_age_sex_adjusted_v1.csv", index=False)
    result = {
        "analysis_id": "DCM_AHR_SUPPRESSION_PROSPECTIVE_VALIDATION_v1",
        "status": "post_development_hypothesis_locked_before_validation",
        "hashes": {
            "freeze": {"path": str(FREEZE), "sha256": FREEZE_SHA},
            "validation_protocol": {
                "path": str(PROTOCOL),
                "sha256": PROTOCOL_SHA,
            },
        },
        "inputs": {"GSE55296": info55, "GSE161472": info16},
        "module_availability": {
            "GSE55296": dict(detail55),
            "GSE161472": dict(detail16),
        },
        "effects": effects.to_dict(orient="records"),
        "GSE161472_age_sex_adjusted": adjusted16.to_dict(orient="records"),
        "generic_control_independent_variance": {
            "GSE55296": independent55,
            "GSE161472": independent16,
        },
        "locked_validation_criteria": criteria,
        "locked_validation_pass": bool(validation_pass),
        "allowed_claim_if_pass": "The post-development DCM-specific AHR-suppression hypothesis was prospectively replicated; this is not validation of the original positive-HF hypothesis.",
        "stop_rule": "If any criterion fails, report the failure and do not change the module, direction, contrasts or thresholds.",
    }
    (OUT / "validation_results_v1.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "GSE55296_primary_M0": [
                    {
                        "contrast": c,
                        "difference": float(r["difference_disease_minus_control"]),
                        "cohen_d": float(r["cohen_d"]),
                        "ci95": r["cohen_d_ci95"],
                        "welch_p": float(r["welch_p_two_sided"]),
                        "holm_q": q[c],
                    }
                    for c, r in primary_effect_names.items()
                ],
                "GSE161472_M0": {
                    "difference": float(ext_row["difference_disease_minus_control"]),
                    "cohen_d": float(ext_row["cohen_d"]),
                    "ci95": ext_row["cohen_d_ci95"],
                    "welch_p": float(ext_row["welch_p_two_sided"]),
                },
                "independent_variance_GSE55296": independent55,
                "criteria": criteria,
                "validation_pass": bool(validation_pass),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
