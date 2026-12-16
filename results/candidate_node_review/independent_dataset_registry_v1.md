# Independent endothelial replication and ARNT perturbation registry

## Independent DKD snRNA/scRNA candidates

### GSE209781

- Human kidney scRNA-seq, 3 DKD and 3 non-diabetic controls.
- Samples: NM01–NM03 and DKD01–DKD03.
- Independent of GSE195460.
- RAW.tar is approximately 996 MB; each sample is an approximately
  150–195 MB archive. It is registered as a feasible future download but was
  not available for the current analysis window.

### GSE271188

- Human kidney snRNA-seq: 4 DKD, 7 control, plus other glomerular diseases.
- Independent of GSE195460.
- RAW.tar is approximately 3.1 GB; the first sample matrix alone is approximately
  97 MB compressed.
- Registered as an independent second candidate, not used in the current run.

### Excluded: HCA kidney integrated snRNA

- HCA kidney contains 13,505 type 2 diabetes cells.
- crosstab: all 13,505 are from `Kidney_Wilson` (8,146) and `Kidney_Wilson2`
  (5,359).
- These projects are related to the current Wilson/GSE195460 resource.
- No other HCA project contains type 2 diabetes cells.
- Therefore HCA kidney is excluded as independent replication.

## Direct human endothelial ARNT perturbation search

- GEO searches returned no human endothelial ARNT knockdown, knockout,
  overexpression, or activation RNA-seq/array dataset.
- GSE294617 is human trophoblast differentiation, not endothelium.
- GSE233064 is mouse heart tissue with endothelial conditional Hif2a knockout;
  the RNA-seq is tissue-level, not ARNT perturbation in human endothelium.
- ARNT remains unresolved and must not be promoted as a validated node.

## Interim conclusion

Independent DKD endothelial snRNA replication requires a future large-data
download. Current tissue-context strengthening uses independent human DKD bulk
GSE273763; cell-type-specific replication remains an explicit open gap.
