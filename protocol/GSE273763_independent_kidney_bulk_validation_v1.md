# GSE273763 independent kidney Bulk tissue-context validation (v1)

**Date:** 2026-12-16
**Status:** locked after metadata inspection and before scoring expression.

## Dataset

GSE273763 contains archived FFPE kidney biopsies from 50 people with DKD and
13 donor controls. It is independent of GSE195460 and the previously analyzed
kidney bulk cohorts. This cohort tests tissue-level context only and cannot
establish endothelial specificity.

## Locked analysis

1. Use the official control-and-DKD counts matrix.
2. Map to the frozen M0, M1, generic inflammation, generic ECM/EMT and
   endothelial-content modules.
3. Normalize with TMM and limma-voom; fit disease versus donor with robust/trend
   empirical Bayes.
4. Also report sample-level module scores and Cohen's d with bootstrap CI.
5. Evaluate the two-axis tissue pattern:
   AHR core lower and activation higher in DKD.
6. Evaluate the strict three-axis pattern separately. Metabolic direction is
   contextual and cannot be changed after results.

No covariate adjustment is prespecified because public series metadata provide
only group and molecular-cluster annotation.
