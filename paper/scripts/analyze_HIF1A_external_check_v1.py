#!/usr/bin/env python3
"""Directional HIF1A shRNA check in four GSE89839 HUVEC samples."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
OUT = PROJECT / "results/human_endothelial_ahr_validation_v1/HIF1A_external_check"
OUT.mkdir(parents=True, exist_ok=True)
RAW = PROJECT / "data/raw/GSE89839"
MODULES = PROJECT / "results/human_endothelial_ahr_validation_v1/module_definitions.json"
FILES = {
    "NS_Nx": "GSM2390691_NS_Nx.txt.gz",
    "shHIF_Nx": "GSM2390692_shHIF_Nx.txt.gz",
    "NS_Hyp": "GSM2390694_NS_Hyp.txt.gz",
    "shHIF_Hyp": "GSM2390695_shHIF_Hyp.txt.gz",
}


def main():
    modules = json.loads(MODULES.read_text())
    targets = set(g for genes in modules.values() for g in genes)
    target_counts = {}
    library_sizes = {}
    for sample, filename in FILES.items():
        path = RAW / filename
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            header = [x.strip('"') for x in fh.readline().rstrip().split("\t")]
            sym_idx = header.index("hgnc_symbol")
            val_idx = len(header) - 1
            total = 0.0
            vals = {}
            for line in fh:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) <= max(sym_idx, val_idx):
                    continue
                try:
                    value = float(fields[val_idx])
                except ValueError:
                    continue
                if not np.isfinite(value):
                    continue
                if not fields[0].strip('"').startswith("__"):
                    total += value
                symbol = fields[sym_idx].strip('"')
                if symbol in targets:
                    vals.setdefault(symbol, []).append(value)
        target_counts[sample] = {g: sum(v) for g, v in vals.items()}
        library_sizes[sample] = total
    genes = sorted(set.intersection(*(set(x) for x in target_counts.values())))
    logcpm = pd.DataFrame(
        {
            sample: [
                np.log2(target_counts[sample][g] / library_sizes[sample] * 1e6 + 1)
                for g in genes
            ]
            for sample in FILES
        },
        index=genes,
    )
    logcpm.to_csv(OUT / "GSE89839_target_logCPM.csv")
    z = logcpm.sub(logcpm.mean(axis=1), axis=0).div(logcpm.std(axis=1, ddof=1), axis=0)
    scores = {}
    for module, module_genes in modules.items():
        available = [g for g in module_genes if g in z.index]
        scores[module] = z.loc[available].mean(axis=0).to_dict()
    result_rows = []
    for context, ns, sh in [
        ("normoxia", "NS_Nx", "shHIF_Nx"),
        ("hypoxia", "NS_Hyp", "shHIF_Hyp"),
    ]:
        for module in modules:
            result_rows.append(
                {
                    "context": context,
                    "module": module,
                    "NS_z": scores[module][ns],
                    "shHIF_z": scores[module][sh],
                    "delta_shHIF_minus_NS": scores[module][sh] - scores[module][ns],
                }
            )
    result = pd.DataFrame(result_rows)
    result.to_csv(OUT / "HIF1A_shRNA_module_direction.csv", index=False)
    pivot = result.pivot(index="module", columns="context", values="delta_shHIF_minus_NS")
    summary = {
        "dataset": "GSE89839",
        "limitation": "one biological replicate per condition; direction only, no donor-level inference",
        "library_sizes": library_sizes,
        "deltas": pivot.to_dict(orient="index"),
        "hypothesis_HIF1A_suppression_lowers_M1": bool(
            pivot.loc["M1_endothelial_activation", "hypoxia"] < 0
            and pivot.loc["M1_endothelial_activation", "normoxia"] < 0
        ),
        "M0_delta_hypoxia": float(pivot.loc["M0_AHR_core", "hypoxia"]),
        "M0_delta_normoxia": float(pivot.loc["M0_AHR_core", "normoxia"]),
    }
    (OUT / "HIF1A_shRNA_results.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(result.to_string(index=False))
    print(summary)


if __name__ == "__main__":
    main()
