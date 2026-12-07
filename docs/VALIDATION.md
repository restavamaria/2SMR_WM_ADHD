# Validation of the repository update

Checked on 1 December 2026. These checks validate the selected scripts and final
reporting; they do not constitute a new execution of the full genetic analyses.

- Compared 62 MR analysis/plotting scripts with their local ADHD2022 duplicates.
  The manuscript-directory copies were the newest available versions.
- Parsed all 75 R scripts without executing their analysis or installation calls.
- Parsed the Python files and checked all seven shell files using `bash -n`.
- Passed LAVA checkpoint tests, including heterogeneous output columns and
  rejection of incomplete/pending checkpoints.
- Passed univariate correction tests for separate pairs, single-phenotype loci,
  missing values, duplicate identifiers and bivariate eligibility.
- Passed summary-statistic formatting tests for four statistic modes and three
  sample-size modes. The data.table-dependent file round-trip test was skipped
  because data.table is not installed in the local validation R library.
- Checked the latest pair preparer against the 22-phenotype LDSC summaries:
  all 22 pairs and their valid sampling-correlation matrices were generated.
- Recomputed LDSC BH correction from the saved 22-pair summary: seven significant
  pairs, agreeing with the supplied adjusted values.
- Ran the final LAVA reporting helper on both saved batches: 85,708 univariate
  rows; 19 eligible tests across 13 loci and 12 FA phenotypes; five nominal and
  two globally eligible-test-corrected associations (ACR and ALIC at locus 382).
  None passed the 22 × 2,495 sensitivity correction. The fixed 0.05/2,495
  univariate screen selected the same tests.
- Regenerated all 220 planned MR rows: 107 available forward and 105 reverse
  estimates. Verified both Bonferroni calculations, all 42 available MR-Egger
  confidence intervals and preservation of the disjoint CST CONMIX confidence
  set. Only forward ALIC weighted median and CONMIX passed the 220-test correction.

Local R syntax/reporting checks used R 4.5.1 on Windows. LAVA itself was not
installed or run locally; the original additional-15 run used R 4.5.2 on Linux,
as recorded in `lava_sessionInfo.txt`. Full GWAS processing, LD operations and
MR estimation were not rerun. See `REPRODUCIBILITY.md` for outstanding environment
and clumping provenance dependencies.
