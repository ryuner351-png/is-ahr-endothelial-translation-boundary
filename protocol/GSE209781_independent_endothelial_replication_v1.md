# GSE209781 independent DKD endothelial replication protocol v1

**Protocol ID:** `GSE209781_INDEPENDENT_ENDOTHELIAL_REPLICATION_v1`  
**Frozen:** 2026-12-16, before inspecting any GSE209781 gene-level expression or disease-score result.

## Question

In an independent human kidney single-cell RNA-sequencing cohort, do the frozen
`M0_AHR_core` and `M1_endothelial_activation` axes show the exploratory
two-axis structure observed in GSE195460: lower AHR-core signal and higher
endothelial-activation signal in DKD endothelial cells?

This is a directional replication analysis, not a threshold-tuned positive
result. Failure is reported as failure, including null and opposite effects.

## Independence and samples

- Discovery source: GSE195460 kidney cortex snRNA-seq.
- Replication source: GSE209781 human kidney scRNA-seq, three DKD (`DKD01`,
  `DKD02`, `DKD03`) and three non-diabetic controls (`NM01`, `NM02`, `NM03`).
- GSE209781 is a distinct study/sample series and does not reuse GSE195460
  donors. The sample-level pseudobulk result is the only inferential unit.

## Frozen modules

Use exactly the modules in `m0_m1_freeze_v1.json`; no substitutions are allowed
when a gene is absent.

- `M0_AHR_core`: `CYP1A1`, `CYP1B1`, `AHRR`, `TIPARP`, `NQO1`, `F3`.
- `M1_endothelial_activation`: `ICAM1`, `SELE`, `CCL2`, `CXCL8`, `IL6`,
  `PTGS2`.
- Secondary `metabolic_ER_stress_reprogramming`: `SLC2A1`, `HK2`, `PFKFB3`,
  `LDHA`, `PGK1`, `ENO1`, `HIF1A`, `VEGFA`, `DDIT3`, `ATF3`, `HSPA5`.
- Generic controls: Hallmark TNFA/NF-kB and Hallmark EMT, each excluding all
  M0 and M1 genes.
- Endothelial-content proxy: `PECAM1`, `VWF`, `KDR`, `EMCN`, `CLDN5`, `CDH5`,
  `TEK`, `FLT1`.

## Cell processing and endothelial identification

1. Use the author-provided count matrices and retained barcodes. Do not
   regenerate cell calls from BAM files unless a sample lacks a count matrix,
   in which case that sample is marked unavailable rather than replaced.
2. Apply the same cell QC to every sample: at least 500 RNA counts, at least
   200 detected genes, and mitochondrial fraction no greater than 20%.
3. Endothelial labels are finalized before any M0, M1, metabolic, generic, or
   content score is inspected:
   - If the archive includes author cell-type annotations, use the published
     endothelial label without outcome-driven relabeling.
   - Otherwise, cluster cells with sample-aware nearest-neighbor graph and
     label a cluster as endothelial only when its positive canonical
     endothelial markers (`PECAM1`, `VWF`, `KDR`, `EMCN`, `CLDN5`, `CDH5`,
     `TEK`, `FLT1`) dominate negative lineage markers (`PTPRC`, `EPCAM`,
     `LRP2`, `SLC34A1`, `PDGFRB`, `ACTA2`, `COL1A1`). Save the cluster-level
     marker table and label map as an audit artifact.
4. Minimum retained endothelial nuclei per donor for the primary pseudobulk
   analysis: 20. A donor below this threshold is excluded and reported.
5. No module gene, threshold, transformation, or cell label may be changed
   after disease scores are viewed.

## Donor-level measurement

1. Sum raw counts over retained endothelial nuclei within each donor.
2. Normalize each donor pseudobulk to `log2(counts per million + 1)`.
3. Standardize each available module gene across donor pseudobulks within the
   cohort, then score each module as the equal mean of available gene z-scores.
4. Report every missing or constant gene. Do not impute or substitute a
   synonym.
5. Form the endothelial decoupling contrast within each donor:
   `M1_endothelial_activation - M0_AHR_core`.

## Prespecified outcomes and statistics

Primary descriptive endpoints are the DKD-minus-control donor-level effect on
`M0_AHR_core`, `M1_endothelial_activation`, and their paired difference.
Secondary endpoints are the metabolic/ER module, generic inflammation, generic
ECM/EMT, and endothelial-content proxy.

- Effect size: Hedges' g, DKD minus control, with Welch 95% confidence interval.
- Exact inference: enumerate all 20 assignments of three DKD labels among six
  donors. One-sided exact permutation P is the fraction with a difference at
  least as large as observed in the prespecified direction.
- Report all individual-donor scores, group summaries, effect sizes, confidence
  intervals, exact permutation P values, missing genes, and cell counts.
- Because n=3 per group, a P value above 0.05 is not evidence of equivalence.
  The replication judgment is based on direction, effect size, paired
  decoupling, and consistency of the two axes, with uncertainty stated
  explicitly.

## Prespecified interpretation

- **Two-axis replication:** DKD shows lower M0 (`g < 0`) and higher M1
  (`g > 0`), and the paired within-donor contrast is positive.
- **Partial replication:** one axis has the expected direction while the other
  is null or opposite; report it as partial and do not call the joint pattern
  replicated.
- **Failed replication:** the paired contrast is not positive, or both axes
  fail the expected direction. Preserve the null/opposite result.
- A result from GSE209781 does not by itself establish universality. It can be
  described only as independent directional replication in a second human
  kidney single-cell cohort.

## Stop rules

- No cohort switching, module editing, alternative normalization, new
  thresholds, or post hoc subgroup search after results are opened.
- If the raw download or matrix format is unusable, record the technical
  failure and move to GSE271188 only under a separately frozen protocol.
- Re-run deterministic calculations after freezing the analysis script and
  compare output hashes.
