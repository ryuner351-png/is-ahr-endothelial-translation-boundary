#!/usr/bin/env python3
"""Prepare metadata, target symbols and Ensembl mappings for AHR validation."""

from __future__ import annotations

import gzip
import json
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
FREEZE = PROJECT / "protocol/m0_m1_freeze_v1.json"
GMT = PROJECT / "data/raw/MSigDB/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"
OUT = PROJECT / "results/human_endothelial_ahr_validation_v1"
OUT.mkdir(parents=True, exist_ok=True)


def read_gmt(path):
    out = {}
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            out[p[0]] = p[2:]
    return out


def parse_series(path):
    titles, geos, descriptions, chars = [], [], [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                geos = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_description"):
                descriptions = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip().split("\t")[1:]])
            elif line.startswith('"ID_REF"'):
                break
    rows = []
    for i, title in enumerate(titles):
        rec = {"sample_id": descriptions[i], "title": title, "gsm": geos[i]}
        for values in chars:
            if i < len(values) and ":" in values[i]:
                k, v = values[i].split(":", 1)
                rec[k.strip().lower()] = v.strip()
        rows.append(rec)
    return pd.DataFrame(rows)


def ensembl_map(symbols):
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens?content-type=application/json"
    data = json.dumps({"symbols": symbols}).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, headers={"Content-Type": "application/json", "Accept": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=60) as response:
        result = json.load(response)
    mapped = {
        symbol: rec["id"]
        for symbol, rec in result.items()
        if isinstance(rec, dict) and rec.get("id")
    }
    return mapped


def main():
    freeze = json.loads(FREEZE.read_text(encoding="utf-8"))
    gmt = read_gmt(GMT)
    m0 = freeze["M0_AHR_core"]["genes"]
    m1 = freeze["M1_endothelial_activation"]["genes"]
    overlap = set(m0 + m1)
    modules = {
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
    target_symbols = list(dict.fromkeys(g for genes in modules.values() for g in genes))
    mapping = ensembl_map(target_symbols)
    missing = sorted(set(target_symbols) - set(mapping))
    (OUT / "module_definitions.json").write_text(
        json.dumps(modules, indent=2), encoding="utf-8"
    )
    (OUT / "ensembl_symbol_map.json").write_text(
        json.dumps(mapping, indent=2), encoding="utf-8"
    )

    # GSE250196: target genes from the RSEM matrix by official Symbol.
    rsem = pd.read_csv(
        PROJECT / "data/raw/GSE250196/GSE250196_RSEM.HUVECs.txt.gz",
        sep="\t",
    )
    rsem = rsem.loc[rsem["Symbol"].isin(target_symbols)].copy()
    rsem["Symbol"] = rsem["Symbol"].astype(str)
    value_cols = [c for c in rsem.columns if c not in {"gene_id", "Symbol"}]
    numeric = rsem[value_cols].apply(pd.to_numeric, errors="coerce")
    numeric.insert(0, "Symbol", rsem["Symbol"])
    grouped = numeric.groupby("Symbol", as_index=True).sum(min_count=1)
    grouped.to_csv(OUT / "GSE250196_target_RGEM_by_symbol.csv")

    meta = parse_series(
        PROJECT / "data/raw/GSE250196/GSE250196_series_matrix.txt.gz"
    )
    meta["sex_male"] = (meta["sex"].str.lower() == "male").astype(int)
    meta["ITE"] = (meta["treatment"] == "ITE").astype(int)
    meta.to_csv(OUT / "GSE250196_metadata.csv", index=False)

    # GSE201780 metadata from column names.
    cols = [
        "DMSO_6_1", "DMSO_6_2", "DMSO_6_3", "DMSO_6_4", "DMSO_6_5",
        "FICZ_6_1", "FICZ_6_2", "FICZ_6_3", "FICZ_6_4", "FICZ_6_5",
    ]
    pd.DataFrame(
        {
            "sample_id": cols,
            "FICZ": [0] * 5 + [1] * 5,
            "treatment": ["DMSO"] * 5 + ["FICZ"] * 5,
        }
    ).to_csv(OUT / "GSE201780_metadata.csv", index=False)
    (OUT / "preparation_summary.json").write_text(
        json.dumps(
            {
                "target_symbol_count": len(target_symbols),
                "mapped_to_ensembl": len(mapping),
                "missing_ensembl_mapping": missing,
                "GSE250196_target_symbols_available": int(grouped.shape[0]),
                "GSE250196_samples": value_cols,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(
        "Prepared modules, mapping, GSE250196 matrix and metadata.",
        "missing mapping",
        len(missing),
    )


if __name__ == "__main__":
    main()
