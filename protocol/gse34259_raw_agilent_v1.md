# GSE34259 raw Agilent reanalysis protocol (v1)

**Date:** 2026-12-16

## Input

- 14 Agilent Feature Extraction one-colour raw scan `.txt.gz` files from
  GSE34259 (7 IS and 7 KCl controls in human umbilical vein endothelial cells).
- Official GPL6480 annotation, excluding ambiguous multi-gene symbols.
- This pipeline is independent of all heart-failure and kidney disease outcome
  data. No disease label may affect feature filtering, normalization, probe
  collapse or gene selection.

## Locked primary processing

1. Read `ProbeName`, `ControlType`, `gProcessedSignal`, `gIsFound`,
   `gIsWellAboveBG`, `gIsFeatNonUnifOL`, `gIsBGNonUnifOL` and
   `gIsSaturated` from each raw scan.
2. Exclude non-gene control features (only `ControlType == 0` probes with an
   unambiguous GPL6480 gene symbol).
3. Mark a probe-sample value valid only if `gIsFound == 1`,
   `gIsWellAboveBG == 1`, neither non-uniform outlier flag is set, and
   saturation is not flagged. Transform
   `gProcessedSignal` to `log2(max(signal, 1))`.
4. Retain probes valid in at least 7 of 14 samples. Within each retained probe,
   impute an invalid value from that probe's median across its valid samples.
5. Quantile-normalize the 14 columns across retained probes using average ranks.
6. Collapse probes with the same unambiguous official gene symbol by the equal
   mean of their quantile-normalized log2 values, without selecting a single
   probe by disease effect.
7. Fit `limma::lmFit` and empirical-Bayes moderation (`eBayes`) with an
   intercept plus `IS_vs_KCl` indicator. Report two-sided moderated P values and
   BH adjusted P values. No disease accessions enter this analysis.

## Technical sensitivity

Repeat the same probe validity, gene collapse and limma model without
between-array quantile normalization, using log2 `gProcessedSignal` directly.
Report the correlation of genome-wide log2 fold changes and the directional
agreement of any frozen module genes between the primary and sensitivity
pipelines.

## M0 formation rule

After viewing only GSE34259 perturbation and technical-QC results:

1. Build a biologically focused primary module M0 from the canonical
   AhR/endothelial activation literature and genes reproducibly supported by
   GSE34259 raw perturbation data.
2. Do not inspect or use GSE116250, GSE57338, GSE161472, GSE55296, GSE183852,
   GSE142025 or GSE30528 disease effects while selecting M0.
3. Preserve M0 as a fixed, interpretable, finite gene set with a fixed direction
   and equal-weight scoring formula. Record every selected and excluded
   canonical marker and its perturbation effect.
4. Freeze the M0 JSON and SHA-256 before calculating any disease-related M0
   score. Genes, directions and weights cannot change after disease results are
   opened.

The primary clinical endpoint is not a P-value chosen after inspecting outcomes:
it is the prespecified standardized disease effect of M0 together with matched
generic-injury controls and a 95% confidence interval.
