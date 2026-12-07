# White matter fractional anisotropy and ADHD

Current analysis scripts for genome-wide genetic correlations (LDSC), local
genetic correlations (LAVA), and bidirectional two-sample Mendelian randomization.
The study evaluates 21 tract-specific FA measures and global average FA.

Only the latest available scripts for the current ADHD2022 analyses are included.
The label **ADHD2022** refers to the GWAS published by Demontis et al. (2023),
with 38,691 cases and 186,843 controls. FA GWAS data are from Zhao et al. (2021),
N=33,292. Proposed clinical imaging and polygenic-score analyses are not included.

## Code map

| Analysis | Scripts | Supplementary table |
| --- | --- | --- |
| FA summary-statistic QC | `code/qc_fa_zhao.py` | Input preparation |
| LDSC heritability and genetic correlation | `code/run_one_*.sh`, `code/launch_*.sh`, `code/summarize_*.py` | 1 |
| LAVA input preparation and analysis | `code/prepare_lava_sumstats.R`, `code/prepare_lava_pairs.R`, `code/run_lava.R` | 2–3 |
| Final combined LAVA reporting | `reporting/summarize_lava.R` | 2–3 |
| FA → ADHD MR and plots | `mr/adhd2022/forward/` | 4 |
| ADHD → FA MR | `mr/adhd2022/reverse/` | 5 |
| MR extraction, corrections and confidence intervals | `reporting/extract_mr_2022.py`, `reporting/finalize_mr_ci.R` | 4–5 |

## Multiple-testing definitions

- **LDSC:** Benjamini–Hochberg FDR across 22 FA–ADHD tests.
- **LAVA univariate:** 0.05 divided by the distinct loci with returned univariate
  results within each FA–ADHD pair. Both traits must pass before bivariate testing.
- **LAVA bivariate:** Bonferroni across all eligible pair–locus tests from the
  22 phenotypes combined (19 in the current results). A sensitivity analysis uses
  all 22 × 2,495 planned combinations. The runner retains batch-level planned-test
  corrections; use the reporting helper for the final manuscript corrections.
- **MR:** Bonferroni across 22 FA phenotypes separately within each method and
  direction. An additional sensitivity correction covers 22 × 5 × 2 = 220
  combinations. Unavailable estimates do not reduce either denominator.

The reporting helpers preserve reported estimates and method-specific instrument
counts. They do not rerun genetic analyses. They reproduce 107 forward and 105
reverse MR estimates, with missing method/phenotype combinations retained.

## Reproduction

See [execution instructions and known dependencies](docs/REPRODUCIBILITY.md).
The [source manifest](docs/source_manifest.tsv) identifies the selected script
versions. The [validation record](docs/VALIDATION.md) distinguishes local checks
from full GWAS/LD analyses, which were not rerun for this repository update.

Supply input GWAS data, LD references and local paths separately. No participant
genotypes, clinical records, individual imaging data, R workspaces, or full GWAS
datasets are distributed in this repository.

## Data and method references

- [Zhao et al. (2021): white matter microstructure GWAS](https://doi.org/10.1126/science.abf3736)
- [Demontis et al. (2023): ADHD GWAS](https://doi.org/10.1038/s41588-022-01285-8)
- [LDSC](https://github.com/bulik/ldsc)
- [LAVA](https://github.com/josefin-werme/LAVA)
- [TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR)
