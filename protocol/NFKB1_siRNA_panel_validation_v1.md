# NFKB1 siRNA endothelial perturbation-panel validation (v1)

**Date:** 2026-12-16
**Status:** locked after metadata inspection and before expression scoring.

## Dataset and limitation

GSE27869 contains 400 gene-knockdown HUVEC microarray profiles. It has no
non-targeting siRNA control. Therefore, NFKB1_KD is compared with the
distributions of the remaining 399 siRNA perturbations rather than an NTC.

## Locked analysis

1. Parse the normalized GSE27869 series matrix and sample titles.
2. Define `NFKB1_KD` as the primary perturbation.
3. Prespecify pathway comparators:
   `NFKB2_KD, RELA_KD, RELB_KD, REL_KD`.
4. Within the 400-array panel, z-standardize each frozen module gene across all
   knockdowns and compute equal-mean module scores.
5. For each target perturbation, report:
   - module score percentile among the other 399 perturbations;
   - empirical two-sided P value from the other-panel distribution;
   - standardized difference relative to the other-perturbation mean/SD;
   - all module effects: M0, M1, generic inflammation, generic ECM/EMT and
     endothelial-content proxy.
6. Interpret lower M1 as a candidate anti-activation effect. M0 must not be
   lower than the panel average. Generic inflammation may decrease as an
   expected NFKB1 on-target effect; generic ECM/EMT and endothelial proxy must
   not indicate broad cellular collapse.

## Candidate threshold

NFKB1 is carried forward as a computational priority only if:

- M1 percentile is below 5%;
- empirical two-sided P<0.05;
- M0 is not below the 25th percentile;
- generic ECM/EMT and endothelial-content proxy are not both decreased below
  the 5th percentile.

Failure ends the NFKB1 computational route and transfers ARNT to wet-lab
validation without rescue by post hoc thresholds.
