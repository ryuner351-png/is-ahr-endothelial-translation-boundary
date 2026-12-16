# Exploratory virtual perturbation and drug-reversal protocol (v1)

**Date:** 2026-12-16

## Status

This is a post-development exploratory computational study. It generates
testable regulators and repurposing candidates from the kidney endothelial
DKD signature. It does not modify the locked heart or kidney primary results.
No computational output from this protocol is treated as experimental proof.

## Endothelial disease signature

1. Use GSE195460 raw counts and the locked endothelial label
   (`cell_type == endothelial cell` or `author_cell_type == ENDO`).
2. Sum counts by donor within endothelial nuclei. Retain the 11 donors that
   passed the locked donor-level representation rule.
3. Filter genes with total count >=20 and detection in >=4 donors.
4. Fit an R `edgeR::DGEList`/`calcNormFactors`/`voom`/`limma` model with
   disease, age, and sex as fixed effects. The donor is the statistical unit.
5. Define the exploratory reversal signature from nominal differential genes:
   absolute log2 fold change >=0.25 and two-sided P<0.05. Select up to 150
   genes from each direction by the largest absolute moderated t.
6. Report all nominal genes, FDR values, and the selected lists. The signature
   is exploratory because 11 donors provide limited FDR power.

## Regression-based virtual suppression and overexpression

1. Use endothelial nuclei only. Normalize each gene as log2(CPM+1), subtract
   the donor mean, and standardize across nuclei.
2. Prespecify regulator candidates:
   `AHR, ARNT, AHRR, NFE2L2, HIF1A, STAT1, NFKB1, RELA, JUN, FOS, PPARG, ESR1`.
3. Prespecify outcome genes: the six M0 genes, six M1 genes, Hallmark generic
   inflammation and ECM/EMT genes, and endothelial-content proxy genes.
4. Fit a multi-output ridge regression from regulator candidates to outcome
   genes. Select ridge alpha by leave-one-donor-out prediction error over a
   fixed alpha grid.
5. Simulate low-state suppression by setting one regulator from its observed
   mean to its 5th percentile. Simulate overexpression by setting it to its
   95th percentile. Propagate only direct regulator-to-gene effects; do not
   claim a multi-layer causal network.
6. Refit after dropping each donor and summarize leave-one-donor-out
   sensitivity of predicted module changes.
7. Report AHR and ARNT as the primary regulator hypotheses. Other regulator
   results are secondary and cannot replace a failed primary simulation.

These predictions are hypothesis-generating. They are not CRISPR knockouts,
CellOracle simulations, validated binding events, or causal effects.

## Bidirectional drug-reversal screen

1. Define disease-up genes as those higher in DKD endothelial pseudobulk.
   Reversal requires a perturbagen to down-regulate this list.
2. Define disease-down genes as those lower in DKD endothelial pseudobulk.
   Reversal requires a perturbagen to up-regulate this list.
3. Query Enrichr with the disease-down list against
   `LINCS_L1000_Chem_Pert_up` and the disease-up list against
   `LINCS_L1000_Chem_Pert_down`.
4. Query the same lists against `Drug_Perturbations_from_GEO_up` and
   `Drug_Perturbations_from_GEO_down` as an orthogonal sensitivity screen.
5. Normalize each perturbagen name by removing dose, time, and cell-line
   suffixes. A prioritized candidate must reverse both directions in primary
   LINCS enrichment and replicate both directions in the GEO drug sensitivity
   screen.
6. Rank by the sum of four `-log10(BH FDR)` terms and require a consistent
   direction across all four queries. Report nominal and adjusted enrichment
   results for all matched candidates.

## Docking gate

Docking is permitted only after the bidirectional and cross-database reversal
filters. The final shortlist is restricted to at most five chemically distinct
compounds. Docking must include known-positive controls, decoy enrichment,
multiple scoring methods, and uncertainty reporting. Binding energies alone
are insufficient. Docking and molecular dynamics remain optional prioritization
steps and require experimental target-engagement validation.

## Reporting boundary

Allowed language:

- “computationally prioritized”
- “predicted to reverse”
- “in silico suppression/overexpression”
- “candidate regulator”

Disallowed language:

- “validated drug”
- “confirmed knockout”
- “proven causal target”
- “binding confirmed”
- “therapeutic effect”
