#!/usr/bin/env python3
"""Apply the frozen per-cell QC thresholds to unfiltered GSE209781 matrices."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread


PROJECT = Path(__file__).resolve().parents[1]
INPUT = PROJECT / "data/raw/GSE209781/samples/extracted"
OUTPUT = PROJECT / "data/processed/GSE209781_qc_v1"


def load_features(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["ensembl_id", "gene_symbol", "feature_type"],
        dtype=str,
    )


def load_selected_barcodes(path: Path, keep: np.ndarray) -> list[str]:
    selected = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for index, line in enumerate(handle):
            if keep[index]:
                selected.append(line.strip())
    if len(selected) != int(keep.sum()):
        raise RuntimeError("Barcode selection count mismatch")
    return selected


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    records = []
    for sample_dir in sorted(p for p in INPUT.iterdir() if p.is_dir()):
        sample = sample_dir.name
        features = load_features(sample_dir / "features.tsv.gz")
        matrix = mmread(sample_dir / "matrix.mtx.gz")
        csc = matrix.tocsc()
        del matrix
        if csc.shape[0] != len(features):
            raise RuntimeError(f"{sample}: feature/matrix dimension mismatch")

        total_counts = np.asarray(csc.sum(axis=0)).ravel().astype(np.int64)
        detected_genes = np.asarray(csc.getnnz(axis=0)).ravel().astype(np.int32)
        mt_mask = features["gene_symbol"].str.startswith("MT-").to_numpy()
        mt_counts = np.asarray(csc[mt_mask, :].sum(axis=0)).ravel()
        mt_fraction = np.divide(
            mt_counts,
            total_counts,
            out=np.zeros_like(mt_counts, dtype=float),
            where=total_counts > 0,
        )
        keep = (
            (total_counts >= 500)
            & (detected_genes >= 200)
            & (mt_fraction <= 0.20)
        )
        barcodes = load_selected_barcodes(sample_dir / "barcodes.tsv.gz", keep)
        x = csc[:, keep].T.tocsr()
        x.data = x.data.astype(np.int32, copy=False)

        obs = pd.DataFrame(
            {
                "sample_id": sample,
                "group": "DKD" if sample.startswith("DKD") else "control",
                "barcode": barcodes,
                "total_counts": total_counts[keep],
                "detected_genes": detected_genes[keep],
                "pct_mt": mt_fraction[keep] * 100.0,
            },
            index=[f"{sample}:{barcode}" for barcode in barcodes],
        )
        var = features.copy()
        var.index = var["ensembl_id"]
        adata = ad.AnnData(X=x, obs=obs, var=var)
        adata.write_h5ad(OUTPUT / f"{sample}_qc.h5ad", compression=None)

        record = {
            "sample_id": sample,
            "group": "DKD" if sample.startswith("DKD") else "control",
            "total_barcodes": int(csc.shape[1]),
            "retained_cells": int(keep.sum()),
            "count_pass": int((total_counts >= 500).sum()),
            "gene_pass": int((detected_genes >= 200).sum()),
            "mt_pass": int((mt_fraction <= 0.20).sum()),
            "median_counts_retained": float(np.median(total_counts[keep])),
            "median_genes_retained": float(np.median(detected_genes[keep])),
            "median_pct_mt_retained": float(np.median(mt_fraction[keep] * 100.0)),
        }
        records.append(record)
        print(json.dumps(record), flush=True)
        del csc, x, adata

    pd.DataFrame(records).to_csv(OUTPUT / "sample_qc_v1.csv", index=False)
    summary = {
        "protocol": "GSE209781_INDEPENDENT_ENDOTHELIAL_REPLICATION_v1",
        "thresholds": {
            "minimum_counts": 500,
            "minimum_genes": 200,
            "maximum_mt_fraction": 0.20,
        },
        "samples": records,
        "total_retained_cells": sum(x["retained_cells"] for x in records),
    }
    (OUTPUT / "sample_qc_v1.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
