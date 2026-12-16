# GSE209781 clustering and endothelial-labeling addendum v1

**Addendum ID:** `GSE209781_CLUSTERING_LABELING_ADDENDUM_v1`  
**Frozen:** 2026-12-16, after matrix-format inspection but before any module score.

The downloaded GSE209781 files are unfiltered Cell Ranger 4 gene-by-barcode
UMI matrices. Protocol v1 already required cell QC and marker-based
endothelial identification but did not fix numerical clustering parameters.
This addendum fixes those parameters without inspecting disease outcomes.

## Cell filtering

Retain barcodes with at least 500 counts, at least 200 detected genes, and
mitochondrial fraction no greater than 20%. These are the original protocol-v1
thresholds.

## Integrated graph

Normalize each retained cell to 10,000 counts and apply `log1p`. Select 3,000
highly variable genes with `sample_id` supplied as the batch key. Scale
expression to a maximum of 10 and calculate 50 principal components. Run
Harmony with `sample_id` as the batch key. Build a 15-neighbor graph and run
Leiden clustering at resolution 0.8 with random state 0.

## Endothelial cluster rule

Positive endothelial markers are `PECAM1`, `VWF`, `KDR`, `EMCN`, `CLDN5`,
`CDH5`, `TEK`, and `FLT1`. Negative lineage markers are `PTPRC`, `EPCAM`,
`LRP2`, `SLC34A1`, `PDGFRB`, `ACTA2`, and `COL1A1`.

A cluster is endothelial when all of the following hold:

1. Its mean positive-marker detection percentage exceeds its mean
   negative-marker detection percentage.
2. At least four positive markers are detected in at least 25% of cluster
   cells.
3. At least one of `PECAM1`, `VWF`, or `KDR` is detected in at least 40% of
   cluster cells.
4. No negative lineage marker is detected in 40% or more of cluster cells.

The cluster-marker table and cell labels are written before any frozen module
score is calculated. No cluster, gene, threshold, or transformation will be
changed after module scores are viewed.
