# Human endothelial candidate-node validation protocol (v1)

**Date:** 2026-12-16

## Scope boundary

This protocol is restricted to the acute IS/AhR-associated endothelial program
and its M0/M1 decoupling. It does not introduce new diseases, new toxin axes, or
unrelated drug classes.

The purpose is to test whether ARNT activation, NFKB1 suppression, or HIF1A
suppression selectively reduces M1 while preserving M0.

## Cell models

- Primary human kidney microvascular endothelial cells (HKMEC) as the primary
  model.
- One independent human endothelial model (primary HUVEC or hiPSC-endothelial
  cells) as replication.
- Passage <=5.
- Three independent biological donors or batches for the pilot.
- Six independent donors or batches for the confirmatory run if the pilot passes.

## IS dose and timing

- Run a viability and target-engagement pilot using IS at 10, 25, 50, 100, and
  250 uM, plus vehicle.
- Renew medium every 24 h.
- Use the highest concentration with >=80% viability and confirm:
  - stable nuclear AHR pathway engagement;
  - measurable CYP1B1/CYP1A1 induction at the early time point;
  - differentiation from the original 1 mM, 4 h acute perturbation.
- Chronic exposure: 48 h.
- Memory branch: 48 h IS -> 24 h washout -> second 24 h vehicle or IS challenge.

The final IS concentration is selected from assay performance and viability,
not from disease-score significance.

## Interventions

### Controls

1. Non-targeting CRISPR/siRNA plus vehicle.
2. Non-targeting CRISPR/siRNA plus chronic IS.
3. AHR ligand positive control (FICZ) to confirm pathway engagement.

### Candidate nodes

1. ARNT activation/overexpression:
   - lentiviral ARNT overexpression or dCas9-VP64 activation;
   - empty-vector control.
2. NFKB1 suppression:
   - two independent siRNAs or CRISPR guides;
   - non-targeting control.
3. HIF1A suppression:
   - two independent siRNAs or CRISPR guides under normoxia and confirmed-hypoxia
     sensitivity;
   - non-targeting control.
4. AHR CRISPR knockout as pathway anchor:
   - two independent guides;
   - non-targeting sgRNA.

## Primary transcriptional outcomes

Measure the final frozen module scores by targeted RT-qPCR and, in the
confirmatory run, RNA-seq:

- M0: CYP1A1, CYP1B1, AHRR, TIPARP, NQO1, F3;
- M1: ICAM1, SELE, CCL2, CXCL8, IL6, PTGS2;
- generic inflammation controls;
- generic ECM/EMT controls;
- endothelial-content controls.

Use at least three reference genes selected from stable expression in the
confirmatory RNA-seq. Module scores use the same equal-weight gene-standardized
definition as the computational study.

## Target engagement and functional outcomes

- Nuclear AHR/ARNT fraction by western blot or imaging.
- ARNT overexpression/activation by qPCR and protein.
- NFKB1 and HIF1A knockdown efficiency by qPCR and protein.
- Endothelial permeability: FITC-dextran flux.
- Leukocyte adhesion: THP-1 or primary monocyte adhesion.
- Angiogenic function: tube formation or sprouting.
- Viability: LDH release and live-cell viability assay.

## Locked selectivity criteria

A candidate node is carried forward only if both independent attempts produce:

1. M1 score at least 30% lower than IS-treated non-targeting control;
2. M0 score at least 80% of IS-treated non-targeting control;
3. generic inflammation and generic ECM/EMT scores not more than 20% higher;
4. viability >=80%;
5. permeability or leukocyte adhesion shows at least 20% improvement;
6. direction replicates in both human endothelial models.

Failure ends computational drug docking for that candidate. No threshold,
module gene, or endpoint may be changed after seeing the experimental result.

## Confirmatory model

Fit donor-level module scores with:

`score ~ IS * intervention * time + baseline + batch + (1|donor)`

The pilot estimates variance and viability. The confirmatory design uses six
independent donors and prespecified contrast estimates with 95% CIs.
