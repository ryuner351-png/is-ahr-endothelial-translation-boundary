#!/usr/bin/env python3
"""Bidirectional, cross-database Enrichr reversal screen for endothelial DKD genes."""

from __future__ import annotations

import concurrent.futures
import json
import math
import re
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
RESULT = PROJECT / "results/virtual_perturbation_v1"
OUT = RESULT / "enrichr_reversal_screen"
OUT.mkdir(parents=True, exist_ok=True)
ENRICHR = "https://maayanlab.cloud/Enrichr"


def multipart_add_list(genes, description):
    boundary = "----CodexEnrichrBoundary7MA4YWxkTrZu0gW"
    parts = []
    for name, value in [
        ("list", "\n".join(genes)),
        ("description", description),
    ]:
        parts.append(
            (
                f"--{boundary}\r\n"
                f'Content-Disposition: form-data; name="{name}"\r\n\r\n'
                f"{value}\r\n"
            ).encode("utf-8")
        )
    parts.append(f"--{boundary}--\r\n".encode("utf-8"))
    body = b"".join(parts)
    req = urllib.request.Request(
        ENRICHR + "/addList",
        data=body,
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    with urllib.request.urlopen(req, timeout=120) as response:
        return json.load(response)["userListId"]


def enrich(user_list_id, library):
    params = urllib.parse.urlencode(
        {"userListId": user_list_id, "backgroundType": library}
    )
    url = ENRICHR + "/enrich?" + params
    last = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=900) as response:
                return json.load(response).get(library, [])
        except Exception as exc:  # noqa: BLE001
            last = exc
    raise RuntimeError(f"Enrichr failed for {library}: {last}")


def normalize_perturbagen(term: str, source: str) -> str:
    text = term.strip()
    if source == "lincs":
        parts = text.split(" ", 2)
        rest = parts[2] if len(parts) == 3 else text
        rest = re.sub(r"^\d+(?:\.\d+)?h-", "", rest, flags=re.I)
        rest = re.sub(r"-\d+(?:\.\d+)?$", "", rest)
        name = rest
    else:
        # Strip species/GSE plus trailing PubChem/DrugBank identifiers.
        name = re.split(r"\s+(?:human|mouse|rat)\s+GSE\d+", text, maxsplit=1, flags=re.I)[0]
        name = re.sub(r"\s+(?:DB\d+|\d+)$", "", name, flags=re.I)
        # Dose-first GEO notation begins with "drug, 2xEC50, ..." after a comma.
        if re.search(r",\s*\d+(?:\.\d+)?\s*(?:xec50|nm|um|µm|mm|mg|ml|d|h)\b", name, re.I):
            name = name.split(",", 1)[0]
    name = name.strip(" ,;-")
    return re.sub(r"\s+", " ", name).lower()


def summarize_library(rows, library, direction):
    by_drug = defaultdict(list)
    for row in rows:
        if len(row) < 9:
            continue
        rank, term, p, z, combined, genes, adj_p = row[:7]
        source = "lincs" if library.startswith("LINCS") else "geo"
        drug = normalize_perturbagen(term, source)
        if not drug:
            continue
        by_drug[drug].append(
            {
                "direction": direction,
                "library": library,
                "drug": drug,
                "term": term,
                "rank": int(rank),
                "p": float(p),
                "z": float(z),
                "combined": float(combined),
                "fdr": float(adj_p),
                "overlap_n": len(genes),
                "overlap_genes": "|".join(genes),
            }
        )
    out = []
    for drug, records in by_drug.items():
        best = min(records, key=lambda x: (x["fdr"], -x["combined"]))
        out.append(
            {
                "direction": direction,
                "library": library,
                "drug": drug,
                "n_terms": len(records),
                "best_term": best["term"],
                "best_rank": best["rank"],
                "best_p": best["p"],
                "best_fdr": best["fdr"],
                "best_combined_score": best["combined"],
                "best_z": best["z"],
                "best_overlap_n": best["overlap_n"],
                "best_overlap_genes": best["overlap_genes"],
                "n_terms_fdr_lt_0_1": sum(r["fdr"] < 0.1 for r in records),
            }
        )
    return out


def main():
    up_genes = (RESULT / "DKD_endothelial_up_top150.txt").read_text().splitlines()
    down_genes = (RESULT / "DKD_endothelial_down_top150.txt").read_text().splitlines()
    if len(up_genes) != 150 or len(down_genes) != 150:
        raise RuntimeError(
            f"Expected 150 genes per direction, got up={len(up_genes)}, down={len(down_genes)}"
        )
    up_id = multipart_add_list(
        up_genes, "GSE195460 endothelial DKD-up signature top150"
    )
    down_id = multipart_add_list(
        down_genes, "GSE195460 endothelial DKD-down signature top150"
    )
    jobs = [
        ("low_genes_drug_up", "lincs", down_id, "LINCS_L1000_Chem_Pert_up"),
        ("high_genes_drug_down", "lincs", up_id, "LINCS_L1000_Chem_Pert_down"),
        ("geo_low_genes_drug_up", "geo", down_id, "Drug_Perturbations_from_GEO_up"),
        ("geo_high_genes_drug_down", "geo", up_id, "Drug_Perturbations_from_GEO_down"),
    ]
    raw = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        future_map = {
            pool.submit(enrich, list_id, library): (direction, source, library)
            for direction, source, list_id, library in jobs
        }
        for future in concurrent.futures.as_completed(future_map):
            direction, source, library = future_map[future]
            rows = future.result()
            raw[direction] = rows
            print(direction, library, "rows", len(rows), flush=True)

    all_summaries = []
    for direction, rows in raw.items():
        library = next(j[3] for j in jobs if j[0] == direction)
        all_summaries.extend(summarize_library(rows, library, direction))
    all_df = pd.DataFrame(all_summaries)
    all_df.to_csv(OUT / "all_drug_direction_summaries.csv", index=False)

    # Join the four reversal directions by normalized perturbagen name.
    required = [
        "low_genes_drug_up",
        "high_genes_drug_down",
        "geo_low_genes_drug_up",
        "geo_high_genes_drug_down",
    ]
    per = {
        d: all_df.loc[all_df["direction"] == d].set_index("drug")
        for d in required
    }
    common = set.intersection(*(set(x.index) for x in per.values()))
    joint = []
    for drug in common:
        rec = {"drug": drug}
        score = 0.0
        for d in required:
            r = per[d].loc[drug]
            rec[f"{d}_fdr"] = r["best_fdr"]
            rec[f"{d}_combined"] = r["best_combined_score"]
            rec[f"{d}_n_terms"] = r["n_terms"]
            rec[f"{d}_n_fdr_lt_0_1"] = r["n_terms_fdr_lt_0_1"]
            rec[f"{d}_best_term"] = r["best_term"]
            score += -math.log10(max(r["best_fdr"], 1e-300))
        rec["four_direction_score"] = score
        rec["passes_all_fdr_lt_0_1"] = all(
            rec[f"{d}_fdr"] < 0.1 for d in required
        )
        rec["passes_all_fdr_lt_0_05"] = all(
            rec[f"{d}_fdr"] < 0.05 for d in required
        )
        joint.append(rec)
    joint_df = pd.DataFrame(joint).sort_values(
        ["passes_all_fdr_lt_0_05", "passes_all_fdr_lt_0_1", "four_direction_score"],
        ascending=[False, False, False],
    )
    joint_df.to_csv(OUT / "joint_four_direction_candidates.csv", index=False)
    summary = {
        "signature_files": {
            "up": str(RESULT / "DKD_endothelial_up_top150.txt"),
            "down": str(RESULT / "DKD_endothelial_down_top150.txt"),
        },
        "enrichr_user_lists": {"up": up_id, "down": down_id},
        "queries": {
            "low_genes_drug_up": "DKD-down genes queried against LINCS L1000 Chem Pert up",
            "high_genes_drug_down": "DKD-up genes queried against LINCS L1000 Chem Pert down",
            "geo_low_genes_drug_up": "orthogonal GEO Drug Perturbations up",
            "geo_high_genes_drug_down": "orthogonal GEO Drug Perturbations down",
        },
        "n_rows": {d: len(rows) for d, rows in raw.items()},
        "n_normalized_drugs_common": len(common),
        "n_all_fdr_lt_0_1": int(joint_df["passes_all_fdr_lt_0_1"].sum()),
        "n_all_fdr_lt_0_05": int(joint_df["passes_all_fdr_lt_0_05"].sum()),
        "top20": joint_df.head(20).to_dict(orient="records"),
    }
    (OUT / "reversal_screen_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(joint_df.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
