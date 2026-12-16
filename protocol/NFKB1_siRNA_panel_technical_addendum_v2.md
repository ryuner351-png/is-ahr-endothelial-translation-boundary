# GSE27869 background-sampling addendum v2

**Created before any GSE27869 expression/module score was inspected.**

The public BioStudies mirror provides the 400 samples only as separate files.
Transfer of all 400 files is feasible but disproportionately slow because of
server connection resets.

To obtain a valid perturbation-panel comparison without inspecting outcomes:

- retain all five prespecified pathway perturbations;
- sample exactly 50 of the other 395 perturbations using Python
  `sample(n=50, random_state=20261216)`;
- write the selected sample IDs to
  `GSE27869_validation_subset_map.csv` before scoring.

All module standardization, percentile, empirical-P and selectivity rules remain
unchanged, except that the background distribution is the prespecified random
50 rather than all remaining perturbations. With 50 background perturbations,
the smallest attainable empirical two-sided P value remains below 0.05.

This sampling is outcome-independent and cannot change the NFKB1 pass
thresholds. It is a transport/resource compromise and is reported as a study
limitation.
