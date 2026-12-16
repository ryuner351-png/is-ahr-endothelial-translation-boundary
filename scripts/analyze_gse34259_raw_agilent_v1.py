#!/usr/bin/env python3
"""QC, normalization and limma analysis of the 14 raw GSE34259 Agilent scans."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
SCRIPTS = PROJECT / "scripts"
if str(SCRIPTS / "vendor") not in sys.path:
    sys.path.insert(0, str(SCRIPTS / "vendor"))
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import analyze_gate_A_IS as base  # noqa: E402
from inmoose_light.limma import eBayes, lmFit, topTable  # noqa: E402


RAW = PROJECT / "data/raw/GSE34259/raw_scans"
SERIES = PROJECT / "data/raw/GSE34259/GSE34259_series_matrix.txt.gz"
ANNOTATION = PROJECT / "data/raw/GPL6480/GPL6480.annot.gz"
PROTOCOL = PROJECT / "protocol/gse34259_raw_agilent_v1.md"
OUT = PROJECT / "results/gse34259_raw_agilent_v1"

CANONICAL = {
    "AHR_core": ["CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "UGT1A1", "F3"],
    "endothelial_activation": [
        "ICAM1",
        "VCAM1",
        "SELE",
        "SELP",
        "CCL2",
        "CXCL8",
        "IL6",
        "IL1B",
        "PTGS2",
        "NFKBIA",
        "TNFAIP3",
        "EDN1",
    ],
    "metabolic_ER_stress": [
        "SLC2A1",
        "HK2",
        "PFKFB3",
        "LDHA",
        "PGK1",
        "ENO1",
        "HIF1A",
        "VEGFA",
        "DDIT3",
        "ATF3",
        "HSPA5",
    ],
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def series_map():
    titles, geos = [], []
    with gzip.open(SERIES, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                geos = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith('"ID_REF"'):
                break
    if len(titles) != 14 or len(geos) != 14:
        raise RuntimeError(f"Expected 14 samples, got titles={len(titles)} geos={len(geos)}")
    is_group = np.asarray([t.upper().startswith("IS") for t in titles], dtype=int)
    if int(is_group.sum()) != 7:
        raise RuntimeError(f"Expected 7 IS samples, got {is_group.sum()}: {titles}")
    return titles, geos, is_group


def read_scan(path: Path, available_probes: set[str]) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    usecols = [
        "ControlType",
        "ProbeName",
        "gProcessedSignal",
        "gIsFound",
        "gIsWellAboveBG",
        "gIsFeatNonUnifOL",
        "gIsBGNonUnifOL",
        "gIsSaturated",
    ]
    df = pd.read_csv(
        path,
        sep="\t",
        skiprows=9,
        usecols=usecols,
        dtype={"ProbeName": str},
        low_memory=False,
    )
    df["ProbeName"] = df["ProbeName"].astype(str)
    df = df.loc[df["ControlType"].astype(float) == 0].copy()
    df = df.loc[df["ProbeName"].isin(available_probes)].copy()
    df = df.drop_duplicates("ProbeName", keep="first")
    df = df.set_index("ProbeName")
    signal = pd.to_numeric(df["gProcessedSignal"], errors="coerce").to_numpy(float)
    flags = pd.DataFrame(index=df.index)
    for col in [
        "gIsFound",
        "gIsWellAboveBG",
        "gIsFeatNonUnifOL",
        "gIsBGNonUnifOL",
        "gIsSaturated",
    ]:
        flags[col] = pd.to_numeric(df[col], errors="coerce").fillna(0).to_numpy()
    valid = (
        np.isfinite(signal)
        & (signal > 0)
        & (flags["gIsFound"].to_numpy() == 1)
        & (flags["gIsWellAboveBG"].to_numpy() == 1)
        & (flags["gIsFeatNonUnifOL"].to_numpy() == 0)
        & (flags["gIsBGNonUnifOL"].to_numpy() == 0)
        & (flags["gIsSaturated"].to_numpy() == 0)
    )
    log2_signal = np.full(len(signal), np.nan, dtype=np.float64)
    log2_signal[valid] = np.log2(signal[valid])
    qc = {
        "rows_annotated_gene_controls_excluded": int(len(signal)),
        "valid_fraction": float(valid.mean()),
        "well_above_bg": int((flags["gIsWellAboveBG"].to_numpy() == 1).sum()),
        "feature_nonuniform_outliers": int((flags["gIsFeatNonUnifOL"].to_numpy() != 0).sum()),
        "background_nonuniform_outliers": int((flags["gIsBGNonUnifOL"].to_numpy() != 0).sum()),
        "saturated": int((flags["gIsSaturated"].to_numpy() != 0).sum()),
        "median_log2_valid": float(np.nanmedian(log2_signal)),
        "iqr_log2_valid": float(
            np.nanpercentile(log2_signal, 75) - np.nanpercentile(log2_signal, 25)
        ),
    }
    return pd.Series(log2_signal, index=df.index, name=path.name), valid.astype(bool), pd.DataFrame(
        [qc]
    )


def quantile_normalize(matrix: np.ndarray) -> np.ndarray:
    sorted_cols = np.sort(matrix, axis=0)
    target = sorted_cols.mean(axis=1)
    out = np.empty_like(matrix, dtype=float)
    for j in range(matrix.shape[1]):
        order = np.argsort(matrix[:, j], kind="mergesort")
        out[order, j] = target
    return out


def limma_table(genes: pd.DataFrame) -> pd.DataFrame:
    design = pd.DataFrame(
        {
            "Intercept": np.ones(genes.shape[1], dtype=float),
            "IS_vs_KCl": GROUP.to_numpy(dtype=float),
        },
        index=genes.columns,
    )
    fit = lmFit(genes, design=design)
    fit = eBayes(fit)
    table = topTable(
        fit,
        coef="column1",
        number=float("inf"),
        adjust_method="fdr_bh",
        sort_by="P",
    )
    table.index.name = "gene"
    # InMoose returns a DataFrame subclass whose constructor expects lfcSE.
    # Convert to a plain pandas frame for downstream selection/merging.
    plain = pd.DataFrame({col: np.asarray(table[col]) for col in table.columns})
    plain.insert(0, "gene", table.index.astype(str))
    return plain


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    protocol_hash = sha256(PROTOCOL)
    probe_map_raw = base.read_platform(ANNOTATION)
    probe_symbol = {p: symbols[0] for p, symbols in probe_map_raw.items()}
    probe_set = set(probe_symbol)
    titles, geos, is_group = series_map()
    GROUP = pd.Series(is_group, index=titles, name="IS_vs_KCl")
    path_by_geo = {}
    for geo in geos:
        matches = list(RAW.glob(f"{geo}_*.txt.gz"))
        if len(matches) != 1:
            raise RuntimeError(f"Expected one raw scan for {geo}, got {matches}")
        path_by_geo[geo] = matches[0]

    series_list, valid_list, qc_rows = [], [], []
    for geo, title in zip(geos, titles):
        values, valid, qc = read_scan(path_by_geo[geo], probe_set)
        values.name = title
        series_list.append(values)
        valid_list.append(valid)
        qc.insert(0, "sample", title)
        qc.insert(1, "gsm", geo)
        qc.insert(2, "group", "IS" if title.upper().startswith("IS") else "KCl")
        qc_rows.append(qc)
    raw_frame = pd.concat(series_list, axis=1)
    valid_frame = pd.concat(
        [pd.Series(v, index=s.index, name=s.name) for s, v in zip(series_list, valid_list)],
        axis=1,
    )
    valid_count = valid_frame.sum(axis=1)
    retained = valid_count >= 7
    raw_frame = raw_frame.loc[retained].copy()
    valid_frame = valid_frame.loc[retained].copy()
    # Impute only invalid probe-sample values using the median of valid values.
    for sample in raw_frame.columns:
        mask = ~valid_frame[sample]
        medians = raw_frame.median(axis=1, skipna=True)
        raw_frame.loc[mask, sample] = medians.loc[mask]
    if raw_frame.isna().any().any():
        raise RuntimeError("Missing values remain after within-probe median imputation")

    raw_values = raw_frame.to_numpy(float)
    quant_values = quantile_normalize(raw_values)
    raw_frame.iloc[:, :] = raw_values
    quant_frame = raw_frame.copy()
    quant_frame.iloc[:, :] = quant_values

    symbols = pd.Series({p: probe_symbol[p] for p in quant_frame.index})
    gene_quant = quant_frame.groupby(symbols, sort=True).mean()
    gene_raw = raw_frame.groupby(symbols, sort=True).mean()

    primary = limma_table(gene_quant)
    sensitivity = limma_table(gene_raw)
    primary.to_csv(OUT / "GSE34259_raw_primary_limma.csv", index=False)
    sensitivity.to_csv(OUT / "GSE34259_raw_no_quantile_sensitivity_limma.csv", index=False)
    gene_quant.to_csv(OUT / "GSE34259_raw_quantile_gene_expression.csv")
    pd.concat(qc_rows, ignore_index=True).to_csv(OUT / "GSE34259_raw_scan_qc.csv", index=False)

    marker_rows = []
    primary_by_gene = primary.set_index("gene")
    sens_by_gene = sensitivity.set_index("gene")
    for module, genes in CANONICAL.items():
        for gene in genes:
            rec = {"module": module, "gene": gene, "present": gene in primary_by_gene.index}
            if gene in primary_by_gene.index:
                p = primary_by_gene.loc[gene]
                s = sens_by_gene.loc[gene]
                rec.update(
                    {
                        "log2FC": float(p["log2FoldChange"]),
                        "moderated_t": float(p["stat"]),
                        "p_value": float(p["pvalue"]),
                        "q_value": float(p["adj_pvalue"]),
                        "no_quantile_log2FC": float(s["log2FoldChange"]),
                        "same_direction_sensitivity": bool(
                            np.sign(p["log2FoldChange"]) == np.sign(s["log2FoldChange"])
                        ),
                    }
                )
            marker_rows.append(rec)
    markers = pd.DataFrame(marker_rows)
    markers.to_csv(OUT / "GSE34259_canonical_marker_results.csv", index=False)
    merged = primary[["gene", "log2FoldChange"]].merge(
        sensitivity[["gene", "log2FoldChange"]],
        on="gene",
        suffixes=("_primary", "_sensitivity"),
    )
    corr = float(
        merged["log2FoldChange_primary"].corr(
            merged["log2FoldChange_sensitivity"]
        )
    )
    summary = {
        "analysis_id": "GSE34259_raw_Agilent_limma_v1",
        "protocol_path": str(PROTOCOL),
        "protocol_sha256": protocol_hash,
        "input_files": [
            {
                "gsm": geo,
                "sample": title,
                "group": "IS" if title.upper().startswith("IS") else "KCl",
                "path": str(path_by_geo[geo]),
                "sha256": sha256(path_by_geo[geo]),
            }
            for geo, title in zip(geos, titles)
        ],
        "annotation_file": str(ANNOTATION),
        "annotation_sha256": sha256(ANNOTATION),
        "retained_probes": int(retained.sum()),
        "genes": int(gene_quant.shape[0]),
        "samples": list(titles),
        "groups": {"IS": 7, "KCl": 7},
        "method": {
            "primary": "log2 gProcessedSignal; QC/detection filter; within-probe median imputation; between-array quantile normalization; equal mean across symbol-matched probes; limma lmFit/eBayes",
            "sensitivity": "same pipeline without between-array quantile normalization",
            "multiple_testing": "BH within each limma table",
        },
        "technical_sensitivity": {
            "genomewide_log2FC_pearson_r": corr,
            "n_genes_compared": int(len(merged)),
        },
        "canonical_markers": markers.to_dict(orient="records"),
        "status": "M0_not_yet_selected; perturbation_data_only",
    }
    (OUT / "GSE34259_raw_agilent_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "retained_probes": int(retained.sum()),
                "genes": int(gene_quant.shape[0]),
                "sensitivity_r": corr,
                "markers": markers.to_dict(orient="records"),
            },
            ensure_ascii=False,
            indent=2,
        )
    )
