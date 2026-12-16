# Human endothelial AHR-activation validation protocol (v1)

**Date:** 2026-12-16
**Status:** locked after metadata inspection and before downloading/scoring
expression outcomes.

## Question

The Phase A regression model suggested that AHR activation may increase M0
while lifting M1 slightly. The practical rescue hypothesis is stricter:
effective AHR activation should increase the AhR-core module M0 and decrease
the endothelial-activation module M1.

This protocol tests that hypothesis in independent human endothelial AHR
ligand datasets.

## Locked datasets

### GSE250196

- Primary human umbilical vein endothelial cells (HUVECs).
- Endogenous AhR ligand ITE vs DMSO.
- 11 controls and 11 ITE-treated samples; sex available.
- Supplementary matrix: RSEM.

### GSE201780

- Primary HUVECs.
- FICZ vs DMSO, 5 per group.
- Supplementary matrix: RNA-seq counts.

### Excluded from primary validation

- GSE234508: all samples received IS plus hypoxia and no DMSO control.
- GSE224806: mouse small-intestinal tissue with endothelial AHR KO; useful only
  as a species- and tissue-mismatched sensitivity analysis using one-to-one
  mouse-human homologs.

## Frozen scoring

Use the exact frozen M0, M1, generic inflammation, generic ECM/EMT and
endothelial-content modules from `m0_m1_freeze_v1.json`.

- GSE250196 RSEM: `log2(max(value, 0) + 1)`.
- GSE201780 counts: TMM normalization and `limma-voom` with robust/trend
  empirical Bayes.
- Within each dataset, z-standardize each available gene and take equal means.
- Report treatment effects as ligand minus DMSO, Cohen's d with 95% bootstrap
  CI, and Welch P values.
- GSE250196 also reports sex-adjusted treatment coefficient using OLS/HC3.
- No gene, direction or weighting changes.

## Locked hypothesis and decision

**Selective AHR-activation rescue hypothesis:**

1. M0 must increase with AHR ligand.
2. M1 must decrease with AHR ligand.
3. The direction must be concordant in both GSE250196 and GSE201780.
4. The result should not be driven solely by an increase in generic
   inflammation or ECM/EMT controls.

If M0 increases but M1 also increases, AHR activation is not a selective rescue
under this definition. If effects are discordant across ligands or datasets,
the result is context-dependent. Failure does not invalidate acute M0 induction.
It rejects the stronger therapeutic-rescue interpretation.
