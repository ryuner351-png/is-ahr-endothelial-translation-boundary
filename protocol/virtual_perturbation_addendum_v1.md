# Addendum: empirical gene-perturbation reversal screen v1

**Date:** 2026-12-16

This post-development addendum complements, but does not replace, the locked
ridge-based virtual perturbation analysis.

Purpose: query Enrichr `Gene_Perturbations_from_GEO_up` and
`Gene_Perturbations_from_GEO_down` with the same endothelial DKD signature.

- Disease-down genes queried against perturbation-up sets identify
  perturbations that increase low-DKD genes.
- Disease-up genes queried against perturbation-down sets identify
  perturbations that decrease high-DKD genes.
- Candidate gene perturbations must reverse both directions and be cross-checked
  with the directional ridge prediction for AHR/ARNT.
- Results are published perturbation associations across heterogeneous cell
  types. They remain in silico candidate rankings and cannot replace endothelial
  CRISPR experiments.
