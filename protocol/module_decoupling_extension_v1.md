# Module-decoupling extension v1

**Status:** Exploratory extension of `CELLTYPE_MODULE_LOCK_20261216_v1`, created after
the locked composite-module result was known and before any disease-level score for
the added generic-injury controls or any bulk-cohort submodule score was computed.

**Purpose:** Test whether the literature-derived Module A is better described as a
set of directionally discordant submodules than as one homogeneous composite
program. This extension cannot retroactively convert the locked exploratory
snRNA analysis into a confirmatory test and cannot be reported as preregistered.

## Fixed module definitions

The three Module A components and their genes remain exactly as locked in
`celltype_module_lock_v1.json`:

1. `AHR_core`
2. `endothelial_activation`
3. `metabolic_ER_stress_reprogramming`
4. `Module_A`: equal mean of the three standardized component scores.

Three additional generic/compartment controls are fixed here:

1. `generic_inflammation`: equal mean of per-gene standardized expression of
   `HALLMARK_TNFA_SIGNALING_VIA_NFKB` after removing any genes already in the
   locked Module A components.
2. `generic_ECM_EMT`: equal mean of per-gene standardized expression of
   `HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION` after removing any genes already
   in the locked Module A components.
3. `endothelial_content_proxy`: equal mean of per-gene standardized expression of
   `PECAM1, VWF, KDR, EMCN, CLDN5, CDH5, TEK, FLT1`. This is a bulk composition
   context proxy only, not deconvolution and not a causal covariate.

MSigDB symbols are taken from the locally downloaded 2026.2 human Hallmark GMT.
No module genes are changed after inspecting disease effects.

## Single-nucleus analysis

Use the already generated strict donor-level module scores for the three locked
Module A components. Add the three controls above using the same raw-count
pseudobulk and within-lineage gene standardization rules as the locked analysis.

Primary descriptive quantities:

- DKD minus control mean difference, Cohen's d, and 95% donor bootstrap CI for each
  component in Endothelial, Fibroblast/stromal and RTEC/PCT.
- Three within-donor decoupling contrasts in Endothelial:
  `activation - AHR_core`, `activation - metabolic_ER`, and
  `AHR_core - metabolic_ER`. Each contrast is formed within donor before the
  disease-vs-control comparison. Welch P values receive BH adjustment across the
  three contrasts.
- Report effect sizes and CIs for every component and contrast, including negative
  or null results. Do not select a positive component post hoc and call it the
  whole Module A.

The dataset contains insufficient myeloid cells and no resolvable myeloid subtype;
no myeloid-specific claim is allowed.

## External bulk tissue-context analysis

These analyses test tissue-level external consistency, not endothelial specificity.

### Cohorts and eligibility

- `GSE30528`, GPL571: microdissected glomeruli; DKD vs control.
- `GSE30529`, GPL571: microdissected tubuli; DKD vs control.
- `GSE104948`, GPL22945 and GPL24120: microdissected glomeruli; Diabetic
  Nephropathy vs living-donor/tumor-nephrectomy controls. Analyze each platform
  separately; platform strata are not independent cohorts.
- `GSE104954`, GPL22945 and GPL24120: tubulointerstitium from the companion
  ERCB resource; same diagnosis rule and platform-specific analysis.
- `GSE142025`: whole-kidney bulk expression. Primary contrast is all DKD
  (`A` advanced + `B` early) vs control (`N`); advanced DKD vs control is a
  secondary contrast.

No non-DKD disease groups in the ERCB resources are included.

### Processing and scoring

- Map unambiguous probes to approved gene symbols; select one probe per symbol by
  largest IQR across all samples in that platform matrix before disease labels are
  used.
- For GPL24120 map Entrez IDs to official symbols with the NCBI Homo sapiens gene
  information file. Do not substitute an alias when a unique mapping is absent.
- Use the provided normalized expression scale. In `GSE142025`, use the supplied
  log-scale expression without further transformation.
- Within each cohort/platform, z-standardize each available gene across samples.
  Score each module as the equal mean of its available gene z-scores. The composite
  Module A is the equal mean of the three component z-scores.
- Report available/missing genes and constant genes for every module and context.

### Statistical quantities and interpretation

- For every context and module, report DKD minus control mean difference,
  Cohen's d, donor/sample bootstrap 95% CI, and Welch two-sided P value.
- Descriptively report the sign pattern:
  `activation > 0`, `AHR_core < 0`, and `metabolic_ER < 0`.
- A tissue-level directional replication is defined as observing this sign pattern
  in at least two of the three glomerular sources (`GSE30528`,
  `GSE104948-GPL22945`, `GSE104948-GPL24120`) and in `GSE142025`, or in at least
  three of those four sources overall. This is a description, not a gate that
  licenses endothelial or causal wording.
- Random-effects summaries are descriptive and must show cohort heterogeneity.
  Bulk scores may reflect cell abundance, injury, or non-endothelial cells and
  cannot replace an endothelial-labeling cohort.

## Allowed narrative strength

**Allowed:** "The locked endothelial composite and external kidney tissue contexts
show submodule discordance that is compatible with selective retention and
decoupling of an acute IS/AhR-associated program in chronic DKD."

**Not allowed without an independent endothelial-enriched cohort:**

- "The acute program is proven to be selectively retained in human DKD endothelial
  cells."
- "Bulk validation proves endothelial specificity."
- "The module is a validated chronic IS-exposure or trained-immunity signature."
- "A finding that is nonsignificant proves absence or failed replication."
