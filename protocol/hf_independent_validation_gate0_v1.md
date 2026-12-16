# Independent heart-failure validation Gate 0 lock (v1)

**Date:** 2026-12-16  
**Status:** cohort selection locked before inspecting any disease-level expression
or M0 score in the candidate validation cohorts.

## Candidate screening decisions

- **GSE161472 — selected as primary independent validation cohort.**
  - Study: chamber-enriched profiles of non-failing and HFrEF human hearts,
    PMID 34088950, BioProject PRJNA678360.
  - Use the left-ventricle subset only: 12 HFrEF and 9 non-failing controls.
  - Age and sex are available for every selected left-ventricular donor.
  - No exact sample identifier matches `GSE116250` or `GSE57338`; the study,
    BioProject and platform are distinct from those development resources.

- **GSE55296 — selected as secondary independent replication cohort.**
  - Left-ventricular tissue: 13 dilated, 13 ischemic and 10 healthy control
    samples.
  - No sample identifier matches `GSE116250`, `GSE57338` or `GSE161472`.
  - Age and sex are not provided in the public series metadata; the primary
    comparison is therefore unadjusted and this limitation must be reported.

- **GSE141910 — rejected as independent validation.**
  - 48 sample identifiers overlap with `GSE57338`; both resources also belong
    to the MAGNet consortium. It may only be used as expanded development or
    sensitivity data, never as independent validation of the old development
    cohort.

- **GSE135055 — rejected as primary validation.**
  - Healthy-control diagnosis is not explicitly encoded for all samples and the
    series combines mRNA and miRNA measurements.

- **GSE165556 — rejected as primary validation.**
  - Only five non-failing controls, with no public age or sex metadata.

- **GSE245825 — rejected.**
  - Disease samples are right-ventricular septal biopsies and the series
    explicitly reuses publicly reanalysed control samples.

## Locked validation roles

1. Primary independent validation: `GSE161472`, left-ventricle subset,
   HFrEF vs non-failing. The GEO-listed `Raw_gene_counts_matrix.txt.gz`
   supplementary file is a zero-byte repository file (verified from the
   server's `Content-Length: 0`); use the public FPKM matrix as the locked
   input and apply `log2(FPKM + 1)` before within-cohort gene standardization.
2. Secondary independent replication: `GSE55296`, dilated and ischemic HF
   groups vs healthy control; report both HF-vs-control and etiology strata.
   Although GEO names the file `count_data.txt.gz`, its values are continuous
   normalized expression rather than integer counts; use `log2(value + 1)`
   before within-cohort gene standardization.

These cohorts will not be used to select or modify M0. M0 must be frozen from
`GSE34259` raw perturbation data and independent AhR priors before scoring
disease effects in the validation cohorts. All disease effects, covariates,
generic-injury controls and failures must be reported as locked.
