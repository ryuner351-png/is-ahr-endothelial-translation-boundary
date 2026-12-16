# HIF1A shRNA external perturbation check (v1)

**Date:** 2026-12-16
**Status:** locked after metadata inspection and before expression scoring.

## Dataset limitation

GSE89839 contains HUVEC shHIF1A and non-silencing controls under normoxia and
hypoxia. It includes one biological replicate per condition. It can test
direction but cannot supply donor-level P values or confirmatory replication.

## Locked direction check

Use the frozen M0, M1, generic inflammation, generic ECM/EMT and
endothelial-content modules. Scores are generated from the provided processed
gene-level expression on the supplied scale after within-condition-set gene
standardization, or log2(x+1) when values are on a linear count/FPKM scale.

Compare:

1. hypoxia shHIF1A vs hypoxia non-silencing;
2. normoxia shHIF1A vs normoxia non-silencing.

The Phase A prediction expects HIF1A suppression to lower M1. Practical
selectivity also requires M0 not to show a substantial decrease. Because there
is one replicate per condition, results are reported only as directional
external perturbation evidence.
