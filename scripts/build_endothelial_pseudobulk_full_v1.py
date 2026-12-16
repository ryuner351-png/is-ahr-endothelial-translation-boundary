#!/usr/bin/env python3
"""Build full endothelial donor pseudobulk counts from GSE195460 raw.X."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from analyze_celltype_modules_v1 import donor_covariates


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
H5AD = PROJECT / "data/raw/GSE195460_CELLxGENE/kidney_cortex_snRNA-seq_GSE195460.h5ad"
OUT = PROJECT / "results/virtual_perturbation_v1"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    adata = ad.read_h5ad(H5AD, backed="r")
    obs = adata.obs.copy()
    donor_ids = sorted(obs["donor_id"].astype(str).unique())
    covariates = donor_covariates(obs).set_index("donor_id").loc[donor_ids]
    endothelial = (
        obs["cell_type"].astype(str).str.lower().eq("endothelial cell")
        | obs["author_cell_type"].astype(str).str.upper().eq("ENDO")
    )
    donor_to_code = {d: i for i, d in enumerate(donor_ids)}
    codes = np.where(
        endothelial,
        obs["donor_id"].astype(str).map(donor_to_code).to_numpy(),
        -1,
    )
    counts = np.zeros((len(donor_ids), adata.n_vars), dtype=np.float64)
    chunk_size = 4096
    for start in range(0, adata.n_obs, chunk_size):
        stop = min(start + chunk_size, adata.n_obs)
        block = adata.raw.X[start:stop]
        chunk_codes = codes[start:stop]
        for code in np.unique(chunk_codes[chunk_codes >= 0]):
            rows = block[chunk_codes == code]
            counts[code] += np.asarray(rows.sum(axis=0)).ravel()
    symbols = adata.var["feature_name"].astype(str).to_numpy()
    frame = pd.DataFrame(counts, index=donor_ids, columns=symbols)
    frame.insert(0, "disease", covariates["disease"].to_numpy())
    frame.insert(1, "age", covariates["age"].to_numpy())
    frame.insert(2, "sex_male", covariates["sex_male"].to_numpy())
    # The first three columns are covariates; genes remain in the CSV header.
    frame.to_csv(OUT / "endothelial_pseudobulk_counts.csv.gz", compression="gzip")
    nuclei_counts = (
        obs.loc[endothelial]
        .groupby("donor_id", observed=True)
        .size()
        .reindex(donor_ids)
        .fillna(0)
        .astype(int)
        .rename("nuclei")
    )
    meta = covariates.reset_index()
    meta["nuclei"] = nuclei_counts.to_numpy()
    meta.to_csv(OUT / "endothelial_pseudobulk_donors.csv", index=False)
    (OUT / "endothelial_pseudobulk_summary.json").write_text(
        json.dumps(
            {
                "n_donors": len(donor_ids),
                "n_endothelial_nuclei": int(endothelial.sum()),
                "n_genes": int(frame.shape[1] - 3),
                "donors": meta.to_dict(orient="records"),
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    print(meta.to_string(index=False))


if __name__ == "__main__":
    main()
