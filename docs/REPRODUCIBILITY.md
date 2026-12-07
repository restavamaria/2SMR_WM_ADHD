# Reproducing the current analyses

## Versions and inputs

The latest MR scripts were selected from the manuscript's `PAPER FINAL/MR results`
directories after comparison with the duplicate ADHD2022 directories. All 62
selected analysis/plotting scripts were at least as recent as the corresponding
alternatives. Modification dates and original SHA-256 hashes are recorded in
`source_manifest.tsv`. Dates establish which file is newest; they do not prove
the exact software environment that produced each saved estimate.

The current LAVA preparation/runner scripts are from November 2026. The available
run record identifies R 4.5.2, LAVA 0.1.5 and data.table 1.18.6.1; see
`lava_sessionInfo.txt`. The LAVA installer example pins commit
`e729a245f7b6923967a96804fbf5246eadf2d6c6`. MR package versions and the exact LDSC
environment lockfile were not recovered and must not be inferred from a current
package installation.

Original inputs and reference panels are required separately. Configuration files
retain the paths used by the latest available scripts; edit local copies for your
environment. No data download or analysis is performed just by cloning this repo.

## LDSC

`python code/qc_fa_zhao.py --help` describes FA QC. Use complete summaries, not the
significant/clumped MR subsets. The script preserves per-SNP N; unavailable INFO
is not fabricated. Supply validated ADHD munged statistics separately; its
original munging command was not recovered.

Copy `code/ldsc_config.sh` to `config/local.ldsc.sh`, update paths and source it.
The munging script also accepts `WM_ADHD_QC_DIR` and uses the `ldsc39` conda
environment. The optional `code/ldsc_modules` server directory was not recovered.
The launchers process 21 phenotypes because ACR was run separately; start with ACR
when reproducing from scratch:

```bash
source config/local.ldsc.sh
bash code/run_one_munge.sh ACR
bash code/launch_munge_fa.sh
bash code/run_one_h2.sh whitematter_ACR_ZHAO2021 "$WM_ADHD_SUMSTATS_DIR/whitematter_ACR_ZHAO2021.sumstats.gz"
bash code/launch_h2_fa.sh
bash code/run_one_rg.sh ACR_ADHD "$WM_ADHD_SUMSTATS_DIR/whitematter_ACR_ZHAO2021.sumstats.gz" "$LDSC_ADHD_SUMSTATS"
bash code/launch_rg_fa.sh
python code/summarize_h2.py --h2-dir "$LDSC_H2_OUTPUT_DIR"
python code/summarize_rg.py --rg-dir "$LDSC_RG_OUTPUT_DIR"
```

## LAVA

The study used two batches: the original seven LDSC-significant pairs and the
additional 15 pairs. All 22 are included in the final local-correlation analysis.
Use `code/lava_config.R` and `code/lava_config_additional15.R` after adapting paths;
the second explicitly selects the 15 added phenotypes and uses a separate output.
Retain the batch phenotype order and seed if reproducing those runs.

The shared installer is `config/install_lava.R`. Copy and configure
`config/lava_install.example.R`, and set `LAVA_INSTALL_CONFIG` to its absolute path.
Run the installer explicitly, then adapt `code/lava_sumstats_config.R` and format
the complete GWAS inputs using `code/prepare_lava_sumstats.R`.

The latest pair preparer is `code/prepare_lava_pairs.R`, which requires explicit
selection. In your local copy of the original-seven config, set
`cfg$selection <- "explicit"` and
`cfg$phenotypes <- c("avgFA","CST","EC","FXST","SCR","SFO","SS")`.
Use the generated `input.info.template.tsv` as `cfg$input_info`. The additional-15
config already sets explicit selection and its generated input-info path; set
`LAVA_BASE_CONFIG` to your edited base config.

```bash
Rscript --vanilla code/prepare_lava_sumstats.R config/local.sumstats.R
Rscript --vanilla code/prepare_lava_pairs.R config/local.lava7.R
Rscript --vanilla code/run_lava.R config/local.lava7.R --check-only
Rscript --vanilla code/run_lava.R config/local.lava7.R
# Repeat prepare_lava_pairs/run_lava with your edited additional-15 config.
Rscript --vanilla reporting/summarize_lava.R /path/to/run7 /path/to/run15 outputs/lava_tables
```

Reference: LAVA UK Biobank European release 1.1, N=100,000, 2,495 GRCh37 loci.
The reporting helper requires `univariate.tsv` and `bivariate.tsv` from each
batch. It recomputes eligibility, checks missing/duplicated bivariate tests and
applies corrections jointly across all 22 pairs. Do not use the runner's
batch-specific `p_bonferroni_planned` or `significant_primary` columns as the final
manuscript correction. Review completion markers, status tables and console logs
before pooling; the helper cannot distinguish a valid univariate exclusion from
an unrecorded failure.

## MR

Forward scripts cover all 22 FA phenotypes; reverse scripts cover the 21 with
available manuscript results. Reverse CST is missing, not a null result.
Dependencies include TwoSampleMR, mr.raps and MendelianRandomization, with plotting
dependencies named inside the scripts. Install these explicitly in an isolated
environment. Review interactive `View()` and installation calls before running.
Provide the named input files in a separate working directory for each analysis;
some plotting scripts also require objects created by the analysis script.

Details relevant to faithful reproduction:

- The scripts commonly call `steiger_filtering()` to annotate data without
  subsequently subsetting on `steiger_dir`.
- Method-specific retained instrument counts are preserved. RAPS and CONMIX
  may receive a different set from methods run inside TwoSampleMR.
- Forward scripts commonly call `mr.raps.overdispersed.robust`; reverse scripts
  commonly call `mr.raps` with option vectors. Preserve the selected defaults
  of the original version instead of silently switching estimators.
- The reverse SS script is named `ADHD2022_SLF.R`, but its input and phenotype
  refer to SS. Its original filename is retained in the SS directory.
- The original clumping logs and exact MR package versions were unavailable.
  Therefore the documented 1,000-kb/r-squared 0.01 clumping settings cannot be
  independently verified from this script collection alone.
- Some reverse scripts retain a historical F-statistic expression involving 27
  instruments. This update does not validate or recompute that expression.

To regenerate the current tables from saved outputs:

```bash
python reporting/extract_mr_2022.py --results-dir "/path/to/MR results" --output-dir outputs/mr_tables
Rscript --vanilla reporting/finalize_mr_ci.R outputs/mr_tables/mr_all2022_intermediate.csv outputs/mr_tables/mr_all2022.csv
```

Expected inputs are `WM Exposures ADHD2022 Outcome/TRAIT_ADHD2022/` and
`ADHD2022 Exposure WM Outcome/ADHD2022_TRAIT/`, containing `res*.csv`,
`mr_raps*.txt` and `mr_conmix*.txt`. The Python file is the latest parameterized
version of the extraction used for the supplementary tables; the R step completes
MR-Egger t intervals with n-2 degrees of freedom. Other symmetric intervals use
the normal approximation; CONMIX retains native confidence sets. Its
`confidence_set` column is authoritative for disjoint intervals, not only `lo`/`hi`.

## Reporting additions and limits

The reporting helpers expose the manuscript's final corrections as reusable
commands; they do not change the original effect estimates or rerun analyses.
Older duplicate scripts, ADHD2019 analyses and unrelated BD/SCZ/MDD work are
excluded. No complete automated script for the web-based functional annotations
was recovered. Clinical/PGS analyses discussed for future work are not included.

The selected analysis files are preserved except for LF line-ending normalization.
The checkpoint test's function-list assertion was updated for the current runner.
`repository_manifest.tsv` records LF-normalized hashes of the published files,
excluding itself. The source manifest records original file hashes separately.
