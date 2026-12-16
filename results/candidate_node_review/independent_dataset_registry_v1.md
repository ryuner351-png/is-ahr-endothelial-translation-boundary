# Independent endothelial replication and ARNT perturbation registry

## Independent DKD snRNA/scRNA candidates

### GSE209781

- Human kidney scRNA-seq, 3 DKD and 3 non-diabetic controls.
- Samples: NM01–NM03 and DKD01–DKD03.
- Independent of GSE195460.
- RAW.tar is approximately 996 MB; each sample is an approximately
  150–195 MB archive. It is registered as a feasible future download but was
  not available for the current analysis window. A frozen replication protocol
  exists at `protocol/GSE209781_independent_endothelial_replication_v1.md`;
  full-matrix download is in progress, and no disease score has been opened.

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
  overexpression, or activation whole-transcriptome RNA-seq/array dataset.
- GSE294617 is human trophoblast differentiation, not endothelium.
- GSE233064 is mouse heart tissue with endothelial conditional Hif2a knockout;
  its deposited RNA-seq is tissue-level and is not ARNT perturbation in human
  endothelium.
- The publication linked to GSE233064 (PMID 40089572, DOI
  `10.1038/s42003-025-07753-1`) does contain direct targeted human endothelial
  ARNT perturbations. In HCMVEC, siARNT reduced ARNT mRNA and increased IL6
  immunofluorescence and ICAM1/VCAM1 mRNA. In HAEC, ARNT overexpression after
  HIF2A siRNA reduced IL6, ICAM1, VCAM1, and TNF mRNA.
- Quantitative re-analysis of Supplementary Data 1 is recorded in
  `results/GSE233064_arnt_source_data_v1/`. The frozen M1 genes IL6 and ICAM1
  support an activation-suppressive ARNT direction, but M0 was not measured,
  the full M1 module was not tested, and the overexpression experiment had a
  HIF2A-knockdown background.
- ARNT therefore has direct targeted human endothelial functional support but
  no eligible human endothelial ARNT perturbation transcriptome. It remains a
  provisional candidate, not a validated causal rescue node.

## Interim conclusion

Independent DKD endothelial snRNA replication requires a future large-data
download. Current tissue-context strengthening uses independent human DKD bulk
GSE273763. Direct human endothelial ARNT functional evidence narrows the ARNT
gap, but cell-type-specific replication and transcriptome-wide ARNT
perturbation remain explicit open gaps.
