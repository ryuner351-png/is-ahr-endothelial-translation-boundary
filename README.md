# IS/AhR endothelial translation-boundary analysis

This repository contains analysis code, locked protocols, aggregate result
tables, figure-generation code, and verified bibliographic metadata for a study
of acute indoxyl sulfate-induced endothelial modules across chronic human kidney
and heart disease contexts.

Manuscript source files, cover letters, supplementary Word documents, and
unpublished narrative drafts are intentionally excluded.

## Public data accessions

- GSE34259: raw Agilent perturbation scans and GPL6480 annotation
- GSE116250 and GSE57338: heart-failure development cohorts
- GSE55296 and GSE161472: independent heart-failure contexts
- GSE195460: kidney cortex single-nucleus RNA sequencing
- GSE209781: independent human DKD kidney single-cell RNA sequencing
  (3 DKD and 3 non-diabetic controls)
- GSE30528, GSE142025, GSE104948, and GSE104954: external kidney tissue contexts
- GSE233064: published human endothelial ARNT perturbation source data
  (targeted qPCR and IL6 immunofluorescence; GSE233064 RNA-seq is mouse tissue)
- MSigDB 2026.2.Hs Hallmark

Raw third-party data are not redistributed in this repository.

## Repository layout

- `protocol/`: locked module, cohort, scoring, and validation protocols with
  checksums
- `scripts/`: analysis and data-validation code
- `results/`: aggregate donor/sample scores and effect-size tables
- `paper/scripts/`: figure-generation and reference-verification code
- `paper/figures/`: publication figures, editable technical workflow, and
  Graphical Abstract
- `paper/source_data/`: source tables used to draw Figures 2–4
- `paper/references_verified.json`: PubMed metadata with Crossref DOI checks

## Main analysis order

1. `scripts/analyze_gse34259_raw_agilent_v1.py`
2. `scripts/analyze_m0_development_bulk_v1.py`
3. `scripts/analyze_dcm_ahr_validation_v1.py`
4. `scripts/analyze_celltype_modules_v1.py`
5. `scripts/analyze_module_decoupling_v1.py`
6. `paper/scripts/generate_figures_R.R`
7. `paper/scripts/official_limma_sensitivity.R`
8. `paper/scripts/statistical_sensitivity_v1.py`
9. `scripts/build_endothelial_pseudobulk_full_v1.py`
10. `paper/scripts/endothelial_signature_limma_voom.R`
11. `scripts/virtual_perturbation_model_v1.py`
12. `paper/scripts/lincs_l1000_reversal_screen_v1.py`
13. `paper/scripts/gene_perturbation_reversal_screen_v1.py`
14. `paper/scripts/prepare_human_endothelial_ahr_validation_v1.py`
15. `paper/scripts/process_GSE201780_voom_v1.R`
16. `paper/scripts/analyze_human_endothelial_ahr_validation_v1.py`
17. `paper/scripts/analyze_NFKB1_siRNA_panel_v1.py`
18. `paper/scripts/analyze_HIF1A_external_check_v1.py`
19. `paper/scripts/process_GSE273763_limma_voom_v1.R`
20. `paper/scripts/analyze_GSE273763_independent_bulk_v1.py`
21. `scripts/analyze_gse233064_arnt_source_data.py`
22. `scripts/prepare_gse209781_qc_v1.py`
23. `scripts/integrate_label_gse209781_v1.py`
24. `scripts/label_gse209781_from_work_v1.py`
25. `scripts/score_gse209781_independent_replication_v1.py`
26. `scripts/analyze_gse116250_subtype_correction_v1.py`
27. `scripts/analyze_hksj_truncated_v1.py`

The scripts use explicit project paths from the original analysis environment.
Adjust the project-root constants when running in another checkout.

## Locked design highlights

- M0 is a six-gene AhR-core score: CYP1A1, CYP1B1, AHRR, TIPARP, NQO1, and F3.
- M1 is a six-gene endothelial-activation score.
- Module membership and direction were frozen before heart-disease scoring.
- The original positive heart-failure hypothesis is reported with its failed
  Gate 2 outcome.
- A DCM-specific hypothesis formed afterward is labelled post-development.
- Kidney composite and submodule results are reported separately.
- All negative, opposing, and null results are retained in aggregate tables.
- GSE116250 subtype effects are recomputed from frozen donor scores under
  `results/gse116250_subtype_correction_v1/`. This corrects a historical memo
  that accidentally repeated GSE57338 subtype numbers under a GSE116250 label.
- The untruncated two-cohort HKSJ scale factor was below one. The modified
  analysis truncates variance scaling at q>=1 and reports the resulting wide,
  k=2-dependent interval under `results/statistical_sensitivity_v1/`.
- Phase A exploratory perturbation and drug reversal results are under
  `results/virtual_perturbation_v1/`. No candidate passed the docking gate.
- Independent human HUVEC AHR-ligand validation is under
  `results/human_endothelial_ahr_validation_v1/`. AHR activation strongly
  induced M0 but did not suppress M1, so the selective-rescue hypothesis failed.
- GSE27869 NFKB1 siRNA-panel validation is under `results/NFKB1_siRNA_panel_v1/`.
  NFKB1_KD showed high rather than low M1, so NFKB1 inhibition was stopped.
- GSE89839 HIF1A shRNA direction checking is under
  `results/human_endothelial_ahr_validation_v1/HIF1A_external_check/`.
- GSE233064 linked publication source data provide direct targeted human
  endothelial ARNT perturbations: HCMVEC siARNT increased IL6 and ICAM1,
  whereas HAEC ARNT overexpression after HIF2A siRNA reduced both. ARNT
  therefore has provisional activation-suppressive support, but no human
  endothelial ARNT perturbation transcriptome, M0 measurement, or IS/DKD
  validation.
- GSE273763 independent kidney bulk validation is under
  `results/GSE273763_independent_bulk_v1/`. Activation elevation replicated,
  whereas AHR suppression did not. Independent DKD endothelial snRNA
  candidates and ARNT evidence gaps are documented under
  `results/candidate_node_review/`.
- GSE209781 supplied an independent endothelial replication under
  `results/GSE209781_independent_replication_v1/`. QC, integration, marker
  labeling, modules, and statistics were frozen before scoring. Endothelial
  pseudobulk reproduced the expected M0 and M1 directions and a positive
  activation-AHR contrast, with wide confidence intervals in a 3-versus-3
  donor design. Exact P values were not significant.

## Computational environment

- Python 3.12
- NumPy, pandas, SciPy, statsmodels, anndata, h5py, scanpy, harmonypy,
  igraph, and leidenalg
- R 4.6.2 with ggplot2 and patchwork
- limma-compatible moderated t-statistics implemented through the
  InMoose-light Python port

## Code and data request

All aggregate files required for the reported effect sizes and figures are
included. The repository contains no participant-level clinical records or
unpublished manuscript text.
