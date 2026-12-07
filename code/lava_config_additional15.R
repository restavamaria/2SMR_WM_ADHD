# Reuse the established installation, GWAS, LD and locus settings.
# Separate preparation/results: never overwrite or rerun the first seven pairs.
source(Sys.getenv("LAVA_BASE_CONFIG",
  unset="/opt/ProDAH/meatavares/WM_ADHD/code/lava_config.R"), local=TRUE)
cfg$selection <- "explicit"
cfg$phenotypes <- c("ACR", "ALIC", "BCC", "CGC", "CGH", "FX", "GCC", "IFO",
                    "PCR", "PLIC", "PTR", "RLIC", "SCC", "SLF", "UNC")
cfg$prepared <- "/opt/ProDAH/meatavares/WM_ADHD/LAVA/prepared_additional15_v2"
cfg$input_info <- file.path(cfg$prepared, "input.info.template.tsv")
cfg$output <- "/opt/ProDAH/meatavares/WM_ADHD/LAVA/results_additional15_run01"
