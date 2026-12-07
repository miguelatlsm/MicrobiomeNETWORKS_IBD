# Optional REVIGO audit

`13_REVIGO_validation.R` checks the study-specific manual REVIGO files against the GO input lists and significant enrichment table. It documents obsolete GO identifiers and compares the REVIGO values with the original adjusted p values. The expected list count is 71. It can flag missing, duplicated or changed data, but its results are not read by module 14. It is kept for transparency and is not a required analysis step.

Run from `R_pipeline` using `source("scripts/optional/13_REVIGO_validation.R")`. The packaged TXT input lists were reconstructed from the saved significant GO table; they are not byte-identical originals. See the REVIGO README. The audit has not been re-executed in R during packaging.
