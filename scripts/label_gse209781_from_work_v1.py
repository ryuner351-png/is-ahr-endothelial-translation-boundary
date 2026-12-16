#!/usr/bin/env python3
"""Seal GSE209781 endothelial labels from the frozen integrated clustering work."""

from __future__ import annotations

import json
import statistics
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


PROJECT = Path(__file__).resolve().parents[1]
OUTDIR = PROJECT / "results/GSE209781_independent_replication_v1"
POSITIVE = ["PECAM1", "VWF", "KDR", "EMCN", "CLDN5", "CDH5", "TEK", "FLT1"]
NEGATIVE = ["PTPRC", "EPCAM", "LRP2", "SLC34A1", "PDGFRB", "ACTA2", "COL1A1"]
CORE = ["PECAM1", "VWF", "KDR"]


def main() -> None:
    adata = ad.read_h5ad(
        OUTDIR / "GSE209781_integrated_cluster_work_v1.h5ad"
    )
    normalized_x = adata.X
    marker_rows = []
    cluster_rule_rows = []
    cluster_labels = {}
    for cluster in sorted(adata.obs["leiden"].cat.categories, key=int):
        mask = (adata.obs["leiden"] == cluster).to_numpy()
        cluster_x = normalized_x[mask, :]
        cluster_values = {}
        for marker in POSITIVE + NEGATIVE:
            indices = np.flatnonzero(
                adata.var["gene_symbol"].astype(str).to_numpy() == marker
            )
            if len(indices) == 0:
                raise RuntimeError(f"Missing canonical marker: {marker}")
            values = np.asarray(cluster_x[:, indices].sum(axis=1)).ravel()
            pct = float(np.count_nonzero(values) / values.size * 100.0)
            mean_log = float(values.mean())
            marker_rows.append(
                {
                    "cluster": cluster,
                    "n_cells": int(mask.sum()),
                    "marker": marker,
                    "marker_type": "positive" if marker in POSITIVE else "negative",
                    "pct_cells_detected": pct,
                    "mean_log_normalized_expression": mean_log,
                }
            )
            cluster_values[marker] = pct
        mean_pos = statistics.mean(cluster_values[m] for m in POSITIVE)
        mean_neg = statistics.mean(cluster_values[m] for m in NEGATIVE)
        positive_at_25 = sum(cluster_values[m] >= 25.0 for m in POSITIVE)
        core_at_40 = any(cluster_values[m] >= 40.0 for m in CORE)
        max_negative = max(cluster_values[m] for m in NEGATIVE)
        endothelial = bool(
            mean_pos > mean_neg
            and positive_at_25 >= 4
            and core_at_40
            and max_negative < 40.0
        )
        cluster_labels[cluster] = "endothelial" if endothelial else "non_endothelial"
        cluster_rule_rows.append(
            {
                "cluster": cluster,
                "n_cells": int(mask.sum()),
                "mean_positive_detection_pct": mean_pos,
                "mean_negative_detection_pct": mean_neg,
                "positive_markers_at_least_25pct": positive_at_25,
                "core_marker_at_least_40pct": core_at_40,
                "max_negative_detection_pct": max_negative,
                "label": cluster_labels[cluster],
            }
        )

    pd.DataFrame(marker_rows).to_csv(
        OUTDIR / "cluster_marker_detection_v1.csv", index=False
    )
    pd.DataFrame(cluster_rule_rows).to_csv(
        OUTDIR / "cluster_annotation_v1.csv", index=False
    )
    adata.obs["endothelial_label"] = adata.obs["leiden"].astype(str).map(cluster_labels)
    endothelial_mask = (
        adata.obs["endothelial_label"] == "endothelial"
    ).to_numpy()
    obs_columns = [
        "sample_id",
        "group",
        "barcode",
        "total_counts",
        "detected_genes",
        "pct_mt",
        "leiden",
        "endothelial_label",
    ]
    adata.obs.loc[
        adata.obs["endothelial_label"] == "endothelial", obs_columns
    ].to_csv(OUTDIR / "cellular_endothelial_labels_v1.csv", index=False)
    endothelial = adata[endothelial_mask].copy()
    endothelial.write_h5ad(
        OUTDIR / "GSE209781_endothelial_cells_v1.h5ad", compression=None
    )
    per_sample = (
        adata.obs.groupby(["sample_id", "group"], observed=True)
        .agg(
            retained_cells=("barcode", "size"),
            endothelial_cells=(
                "endothelial_label",
                lambda x: int((x == "endothelial").sum()),
            ),
        )
        .reset_index()
    )
    per_sample["endothelial_fraction"] = (
        per_sample["endothelial_cells"] / per_sample["retained_cells"]
    )
    per_sample.to_csv(OUTDIR / "endothelial_composition_v1.csv", index=False)
    summary = {
        "total_retained_cells": int(adata.n_obs),
        "total_endothelial_cells": int(endothelial_mask.sum()),
        "clusters": int(adata.obs["leiden"].nunique()),
        "endothelial_clusters": sorted(
            [
                cluster
                for cluster, label in cluster_labels.items()
                if label == "endothelial"
            ],
            key=int,
        ),
        "per_sample": per_sample.to_dict(orient="records"),
    }
    (OUTDIR / "integration_labeling_summary_v1.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
