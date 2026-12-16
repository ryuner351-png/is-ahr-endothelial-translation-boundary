#!/usr/bin/env python3
"""Query Enrichr GEO gene-perturbation libraries with the endothelial DKD signature."""

from __future__ import annotations

import concurrent.futures
import json
from pathlib import Path

import pandas as pd

from lincs_l1000_reversal_screen_v1 import enrich, multipart_add_list


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RESULT = PROJECT / "results/virtual_perturbation_v1"
OUT = RESULT / "gene_perturbation_reversal_screen"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    up_genes = (RESULT / "DKD_endothelial_up_top150.txt").read_text().splitlines()
    down_genes = (RESULT / "DKD_endothelial_down_top150.txt").read_text().splitlines()
    up_id = multipart_add_list(up_genes, "GSE195460 endothelial DKD-up")
    down_id = multipart_add_list(down_genes, "GSE195460 endothelial DKD-down")
    queries = [
        ("low_genes_perturbation_up", down_id, "Gene_Perturbations_from_GEO_up"),
        ("high_genes_perturbation_down", up_id, "Gene_Perturbations_from_GEO_down"),
    ]
    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        fmap = {
            pool.submit(enrich, uid, lib): (direction, lib)
            for direction, uid, lib in queries
        }
        for future in concurrent.futures.as_completed(fmap):
            direction, lib = fmap[future]
            rows = future.result()
            results[direction] = rows
            print(direction, lib, len(rows), flush=True)

    summary = {"user_lists": {"up": up_id, "down": down_id}, "directions": {}}
    for direction, rows in results.items():
        records = []
        for row in rows[:1000]:
            rank, term, p, z, combined, genes, adj_p = row[:7]
            records.append(
                {
                    "rank": int(rank),
                    "term": term,
                    "p": float(p),
                    "z": float(z),
                    "combined": float(combined),
                    "fdr": float(adj_p),
                    "n_genes": len(genes),
                    "genes": "|".join(genes),
                }
            )
        pd.DataFrame(records).to_csv(OUT / f"{direction}_top1000.csv", index=False)
        summary["directions"][direction] = {
            "n_terms": len(rows),
            "top20": records[:20],
        }
    (OUT / "gene_perturbation_screen_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    for direction, data in summary["directions"].items():
        print("\n", direction)
        for r in data["top20"]:
            print(r["rank"], r["term"], r["fdr"], r["combined"])


if __name__ == "__main__":
    main()
