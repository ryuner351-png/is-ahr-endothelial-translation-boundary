# DCM-specific AHR suppression: prospective validation lock (v1)

**Date:** 2026-12-16

## Status and provenance

This is a **new, post-development hypothesis**, not a redefinition of the failed
positive M0 Gate 2 endpoint.

After `M0_AHR_core` failed the prespecified positive HF hypothesis, development
data revealed an etiology-dependent pattern:

- GSE116250: DCM vs NF `d=−0.342`; ICM vs NF `d=+0.155`;
  DCM vs ICM `d=−0.465`.
- GSE57338: DCM vs NF `d=−0.420`; ICM vs NF `d=+0.029`;
  DCM vs ICM `d=−0.444`.

The direction and direct DCM–ICM contrast were consistent across both
development cohorts. This hypothesis was formed before any disease score was
calculated in `GSE55296` or `GSE161472`.

## Frozen module and direction

Use the exact `M0_AHR_core` genes already frozen in
`m0_m1_freeze_v1.json`:
`CYP1A1, CYP1B1, AHRR, TIPARP, NQO1, F3`.

The new disease direction is **lower in DCM than control and lower in DCM than
ICM**. Modules, weights and direction will not change after validation results
are opened. `M1_endothelial_activation` and the composite remain secondary and
cannot rescue the primary endpoint.

## Validation cohorts and roles

### Primary etiology-stratified validation: GSE55296

- The deposited matrix has 36 columns, but its official readme maps only 33
  column headers to sample titles. `G1`, `G105` and `G110` have no unique
  mapping in the readme, series metadata, BioSample or SRA metadata.
- Before inspecting any disease effect, exclude those three unmapped columns
  rather than infer their diagnosis from expression.
- The locked analysis therefore uses 33 uniquely mapped left-ventricular
  samples: 12 DCM, 11 ICM and 10 healthy controls.
- No public age or sex metadata; no covariate adjustment is possible.
- Input is `GSE55296_count_data.txt.gz`. Its values are continuous normalized
  expression rather than integer counts; apply `log2(value + 1)`.
- Co-primary contrasts:
  1. DCM vs control.
  2. DCM vs ICM.
- `M0_AHR_core` and all secondary modules are scored with the same locked rule:
  within-cohort gene z-standardization, then equal mean over available genes.

### External directional support: GSE161472

- Left-ventricle subset only: 12 HFrEF and 9 non-failing controls.
- Cause is not separately encoded in public metadata, so this cohort can test
  overall HFrEF direction but cannot prove DCM specificity.
- Apply `log2(FPKM + 1)` to the public FPKM matrix.
- Age and sex are available; report both unadjusted and adjusted HFrEF effects.

## Locked validation success criteria

For primary validation in GSE55296, **both co-primary contrasts must satisfy**
all of the following:

1. Direction is negative for DCM relative to control and DCM relative to ICM.
2. Cohen's `d≤−0.30`.
3. Donor/sample bootstrap 95% CI excludes zero.
4. Two-sided Welch `P<0.05` and Holm adjusted `q<0.05` across the two
   co-primary contrasts.

M0 must also retain at least 25% independent variance after generic
inflammation, generic ECM/EMT and endothelial-content proxy scores.

External support requires a negative unadjusted HFrEF-vs-NF point estimate in
GSE161472. A positive point estimate fails external support even if another
cohort were positive. Age/sex-adjusted GSE161472 results are reported but do not
replace the locked unadjusted directional criterion.

## Reporting and stop rules

- Report M0, M1, composite and all generic controls for every cohort and
  contrast, including failures.
- Do not change genes, direction, contrast definitions, transformations or
  thresholds after opening validation outcomes.
- If any primary criterion fails, do not search for a different validation
  endpoint; the paper returns to a limited/negative result.
- If all criteria pass, the strongest permitted claim is:
  “A prespecified post-development hypothesis derived from two cardiac cohorts
  was prospectively replicated in an independent etiology-stratified cohort:
  the IS/AhR core is suppressed in DCM relative to controls and ICM.”

It still cannot be called a toxin-driven mechanism, trained immunity, a
therapeutic target, or validation of the original positive-HF M0 hypothesis.
