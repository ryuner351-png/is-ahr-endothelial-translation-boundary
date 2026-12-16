#!/usr/bin/env python3
"""Evaluate NFKB1_KD relative to the 399 other siRNA perturbations in GSE27869."""

from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
OUT = PROJECT / "results/NFKB1_siRNA_panel_v1"
OUT.mkdir(parents=True, exist_ok=True)
RAW = PROJECT / "data/raw/GSE27869"
FILES = RAW / "processed_files"
ANNOT = PROJECT / "data/raw/GPL4044/GPL4044.annot.gz"
MODULES = PROJECT / "results/human_endothelial_ahr_validation_v1/module_definitions.json"


def valid_symbol(value):
    s = str(value).strip()
    return bool(s) and s not in {"---", "NA", "N/A"} and not any(
        x in s for x in ["///", ";", ","]
    )


def read_gpl(path):
    header = None
    in_table = False
    mapping = {}
    symbol_idx = None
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
                candidates = [
                    i for i, h in enumerate(header)
                    if re.search(r"gene.?symbol|symbol", h, re.I)
                ]
                if not candidates:
                    raise RuntimeError(f"No symbol column in GPL4044: {header}")
                symbol_idx = candidates[0]
                continue
            if len(fields) <= symbol_idx:
                continue
            probe = fields[0].strip().strip('"')
            symbol = fields[symbol_idx].strip().strip('"')
            if probe and valid_symbol(symbol):
                mapping.setdefault(probe, []).append(symbol)
    return {p: s for p, s in mapping.items() if len(set(s)) == 1}


def main():
    modules = json.loads(MODULES.read_text())
    target_symbols = set(g for genes in modules.values() for g in genes)
    probe_map = read_gpl(ANNOT)
    target_probes = {
        p: symbols[0] for p, symbols in probe_map.items()
        if symbols[0] in target_symbols
    }
    sample_map = pd.read_csv(RAW / "GSE27869_validation_subset_map.csv")
    frames = []
    observed_symbols = None
    for idx, row in sample_map.iterrows():
        path = FILES / row["file"]
        if not path.exists() or path.stat().st_size != int(row["expected_bytes"]):
            raise RuntimeError(f"Missing/incomplete sample file: {path}")
        df = pd.read_csv(path, sep="\t", dtype={"Reporter Identifier": str})
        df = df.loc[df["Reporter Identifier"].isin(target_probes)].copy()
        df["symbol"] = df["Reporter Identifier"].map(target_probes)
        df["value"] = pd.to_numeric(df["VALUE"], errors="coerce")
        gene_values = df.groupby("symbol")["value"].mean()
        frames.append(gene_values.rename(row["title"]))
    matrix = pd.concat(frames, axis=1)
    matrix.index.name = "symbol"
    matrix.to_csv(OUT / "GSE27869_target_gene_expression_by_siRNA.csv")

    z = pd.DataFrame(index=matrix.index, columns=matrix.columns, dtype=float)
    constant = []
    for gene, row in matrix.iterrows():
        sd = row.std(ddof=1)
        if not np.isfinite(sd) or sd <= 0:
            constant.append(gene)
        else:
            z.loc[gene] = (row - row.mean()) / sd
    scores = []
    for module, genes in modules.items():
        available = [g for g in genes if g in z.index and z.loc[g].notna().all()]
        score = z.loc[available].mean(axis=0)
        scores.append(score.rename(module))
    scores = pd.concat(scores, axis=1)
    scores.index.name = "perturbation"
    scores.to_csv(OUT / "GSE27869_module_scores_400_siRNA.csv")

    targets = ["NFKB1_KD", "NFKB2_KD", "RELA_KD", "RELB_KD", "REL_KD"]
    background = sample_map.loc[
        sample_map["role"] == "background_random50", "title"
    ].tolist()
    rows = []
    for target in targets:
        if target not in scores.index:
            continue
        for module in modules:
            other = scores.loc[background, module]
            value = float(scores.loc[target, module])
            mean_other = float(other.mean())
            sd_other = float(other.std(ddof=1))
            percentile = float((1 + (other < value).sum()) / (len(other) + 1) * 100)
            empirical_p = float(
                (1 + (np.abs(other - mean_other) >= abs(value - mean_other)).sum())
                / (len(other) + 1)
            )
            rows.append(
                {
                    "perturbation": target,
                    "module": module,
                    "score": value,
                    "percentile": percentile,
                    "empirical_p_two_sided": empirical_p,
                    "standardized_difference_vs_other_399": (
                        (value - mean_other) / sd_other
                    ),
                    "other_mean": mean_other,
                    "other_sd": sd_other,
                }
            )
    effects = pd.DataFrame(rows)
    effects.to_csv(OUT / "candidate_node_panel_effects.csv", index=False)

    nf = effects.loc[effects["perturbation"] == "NFKB1_KD"].set_index("module")
    criteria = {
        "M1_percentile_lt_5": bool(nf.loc["M1_endothelial_activation", "percentile"] < 5),
        "M1_empirical_p_lt_0_05": bool(
            nf.loc["M1_endothelial_activation", "empirical_p_two_sided"] < 0.05
        ),
        "M0_percentile_ge_25": bool(
            nf.loc["M0_AHR_core", "percentile"] >= 25
        ),
        "generic_ECM_and_proxy_not_both_lt_5": bool(
            not (
                nf.loc["generic_ECM_EMT", "percentile"] < 5
                and nf.loc["endothelial_content_proxy", "percentile"] < 5
            )
        ),
    }
    result = {
        "analysis_id": "NFKB1_SIRNA_PANEL_VALIDATION_v1",
        "n_perturbations": int(scores.shape[0]),
        "candidate_perturbations": targets,
        "background_definition": "outcome-independent random sample of 50 non-candidate siRNAs (seed 20261216)",
        "constant_or_unavailable_module_genes": constant,
        "candidate_effects": effects.to_dict(orient="records"),
        "NFKB1_criteria": criteria,
        "NFKB1_pass": bool(all(criteria.values())),
    }
    (OUT / "NFKB1_panel_results.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        effects.loc[
            effects["perturbation"].eq("NFKB1_KD")
        ][
            [
                "module", "score", "percentile", "empirical_p_two_sided",
                "standardized_difference_vs_other_399",
            ]
        ].to_string(index=False)
    )
    print("NFKB1 pass", result["NFKB1_pass"], criteria)


if __name__ == "__main__":
    main()
