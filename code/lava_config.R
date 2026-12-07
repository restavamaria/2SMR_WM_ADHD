# Paper analysis configuration. Shared installation settings are sourced separately.
# LAVA_INSTALL_CONFIG can override the shared config path for another environment.
source(Sys.getenv("LAVA_INSTALL_CONFIG",
  unset="/opt/ProDAH/PsychGenLab/lava/lava_install_config.R"), local=TRUE)
cfg <- c(cfg, list(
  rg_summary="/opt/ProDAH/meatavares/WM_ADHD/LDSC/rg/rg_FA_ADHD_summary.tsv",
  h2_summary="/opt/ProDAH/meatavares/WM_ADHD/LDSC/h2/h2_summary.tsv",
  fa_pattern="/opt/ProDAH/meatavares/WM_ADHD/LAVA/inputs/{phenotype}.lava.tsv",
  adhd_source="/opt/ProDAH/summaries/QC/ADHD_DEMONTIS2022.csv",
  adhd_sumstats="/opt/ProDAH/meatavares/WM_ADHD/LAVA/inputs/ADHD_DEMONTIS2022.lava.tsv",
  adhd_cases=38691L,
  adhd_controls=186843L,
  prepared="/opt/ProDAH/meatavares/WM_ADHD/LAVA/prepared",
  input_info="/opt/ProDAH/meatavares/WM_ADHD/LAVA/input.info.tsv",
  ref_prefix="/opt/ProDAH/PsychGenLab/lava/reference/lava-ukb-v1.1",
  reference_release="1.1",
  reference_population="UK Biobank European ancestry",
  reference_n=100000L,
  # GRCh37 inferred from coordinate spot-check against Ensembl (see README).
  loci="/opt/ProDAH/PsychGenLab/lava/reference/lava.GRCh37_hg19.locfile",
  reference_build="GRCh37",
  loci_build="GRCh37",
  output="/opt/ProDAH/meatavares/WM_ADHD/LAVA/results_run01",
  seed=20261013L
))
