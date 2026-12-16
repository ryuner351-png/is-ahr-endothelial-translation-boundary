# Study Protocol v1 — IS-first endothelial program

**Study title:** An Indoxyl Sulfate–Responsive Endothelial Program Shared Across Diabetic Kidney Disease and Heart Failure: Exploratory Discovery and Locked Validation

**Protocol date:** 2026-12-14  
**Working directory:** `C:\Users\yunar\Desktop\1214`

## Material Passport

- **ID:** IS_EC_PROGRAM_20261214
- **Type:** Computational multi-omics research project
- **Current stage:** Gate A-IS complete; development projection complete; locked validation not started
- **Verification status:** ANALYZED (not externally locked/verified)
- **Data class:** human public processed expression data and public platform annotation
- **No external upload:** all analyses run locally

## Primary objective

Test whether an indoxyl sulfate (IS)-responsive endothelial transcriptional program is concordantly represented across diabetic kidney disease (DKD) tissue and heart failure myocardium and whether that representation is enriched in endothelial cells beyond generic injury programs.

## Exposure program

1. **Primary perturbation source:** GSE34259, human umbilical vein endothelial cells treated with 1 mM IS or 1 mM KCl for 4 h, n=7 per group.
2. **Annotation:** GPL6480 annotation; ambiguous multi-gene probes excluded; one probe per HGNC symbol selected by the largest probe IQR computed across all 14 samples before group labels were used.
3. **Primary differential analysis:** limma-style linear model with empirical-Bayes variance moderation (`lmFit` followed by `eBayes`) comparing IS with KCl.
4. **Primary effect/FDR thresholds for a sparse program:** |log2FC| ≥ 0.50 and BH FDR < 0.05.
5. **Pre-specified fallback:** if fewer than 20 genes pass in either direction, do not force a sparse bidirectional gene set. Use the complete frozen moderated-t ranking as a continuous signed-rank program with equal spacing from −1 to +1 over the ranking. This fallback was triggered by the observed result.
6. **TMAO status:** conditional secondary branch only. TMAO will not re-enter the primary program unless SRA raw-count reconstruction, marker direction, and disease-direction checks pass.

## Development and validation cohorts

### Exploratory development

- **Kidney:** GSE142025, gene-level expression for 21 advanced DN, 6 early DN, and 9 controls.
- **Heart:** GSE116250, RPKM for 14 non-failing controls, 37 DCM, and 13 ICM; age and sex available.
- **Status:** both cohorts were viewed during the earlier lightweight feasibility pilot and are not blind or locked validation sets.

### Reserved locked validation

- **Kidney:** GSE30528.
- **Heart:** GSE57338.
- **Rule:** do not inspect disease-level IS-program effects in these cohorts until the program representation and scoring rule are finalized and frozen.

## Gate A-IS result

The sparse threshold did not pass. The result is recorded under `FALSE_ALARM_GUARD`: thresholds are not loosened after viewing results, and full ranked-list fallback is used.

## Gate B provisional rule

Advance to locked validation only if the frozen program shows concordant, non-random disease associations in both development tissues and survives generic injury/program controls. The current continuous-rank development analysis is exploratory and cannot replace a locked Gate B decision.

## Gate C future rule

Single-cell and snATAC analyses begin only after a later bulk gate passes under a newly frozen program version. The formal model remains a donor×cell-type Pseudobulk linear mixed model with disease×cell-type interactions and pre-specified donor/nucleus thresholds.

## Reproducibility

- Raw input files and hashes are listed in `data/processed/raw_data_manifest.json`.
- Scripts are in `scripts/`.
- Results are in `results/`.
- Logs are in `logs/`.
- Python dependencies used for the current stage are installed in `C:\Users\yunar\Desktop\1214\work\pylibs2`; the InMoose limma port is vendored under `scripts/vendor/inmoose_light`.

## Current decision

**Do not proceed to locked validation or single-cell work yet.** Review whether the perturbation ranking needs pre-specified expression/variance filtering or a more robust representation based only on perturbation-data quality. Any revised representation is model development and must be documented as post-development before GSE30528/GSE57338 are opened.
