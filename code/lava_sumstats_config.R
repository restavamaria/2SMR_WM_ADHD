# Data-specific configuration. Put the reusable script in the shared LAVA folder.
# Edit mappings explicitly: A1 must be the allele used for the signed effect.
source(Sys.getenv("LAVA_INSTALL_CONFIG",
  unset="/opt/ProDAH/PsychGenLab/lava/lava_install_config.R"), local=TRUE)
prep <- list(r_library=cfg$r_library, jobs=list(
  ADHD=list(
    input="/opt/ProDAH/summaries/QC/ADHD_DEMONTIS2022.csv",
    output="/opt/ProDAH/meatavares/WM_ADHD/LAVA/inputs/ADHD_DEMONTIS2022.lava.tsv",
    columns=c(SNP="SNP", A1="A1", A2="A2", BETA="BETA", P="P",
              N_CASE="Nca", N_CONTROL="Nco"),
    statistics="beta_p",
    sample_size=list(mode="case_control", definition="total")
  )
))
for (ph in c("ACR", "ALIC", "avgFA", "BCC", "CGC", "CGH", "CST", "EC", "FX", "FXST",
             "GCC", "IFO", "PCR", "PLIC", "PTR", "RLIC", "SCC", "SCR", "SFO", "SLF", "SS", "UNC")) {
  prep$jobs[[ph]] <- list(
    input=paste0("/opt/ProDAH/summaries/QC/whitematter_ZHAO2021/whitematter_", ph, "_ZHAO2021.csv"),
    output=paste0("/opt/ProDAH/meatavares/WM_ADHD/LAVA/inputs/", ph, ".lava.tsv"),
    columns=c(SNP="SNP", A1="A1", A2="A2", BETA="BETA", P="P", N="N"),
    statistics="beta_p", sample_size=list(mode="column", definition="total")
  )
}
# Other supported modes:
# statistics="z"       : map Z to a signed Z column.
# statistics="or_p"    : map OR and P; never label OR as BETA.
# statistics="beta_se" : map BETA and SE on the SAME scale (log OR + its SE).
# sample_size=list(mode="constant", definition="total", value=VERIFIED_TOTAL_N)
# Use a constant only if justified by the GWAS metadata; do not replace variable N.
