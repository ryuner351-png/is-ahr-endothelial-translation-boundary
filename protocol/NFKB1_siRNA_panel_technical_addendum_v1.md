# GSE27869 technical addendum v1

The NCBI series matrix is a single 44 MB file with severe per-connection rate
limiting. The same 400 GSE27869 samples are available as official processed
per-sample result tables in the BioStudies mirror of E-GEOD-27871
(`GSM*_sample_table.txt`).

This addendum changes only the file transport format. Analysis still uses the
official normalized VALUE column, GPL4044 annotation, the 400 GSE27869
siRNA-knockdown samples, all 399 non-target perturbations as background, and the
locked percentile/empirical-P/selectivity rules. No outcome has been inspected
when this transport change is made.
