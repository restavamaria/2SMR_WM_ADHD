# Base R only. source() loads the function without reading/writing data.
# CLI: Rscript prepare_lava_pairs.R CONFIG.R
prepare_lava <- function(config_file) {
source(config_file, local=TRUE)
stopifnot(exists("cfg", inherits=FALSE),
  all(c("rg_summary", "h2_summary", "prepared", "fa_pattern", "adhd_sumstats",
        "adhd_cases", "adhd_controls") %in% names(cfg)))
stopifnot(length(cfg$adhd_cases) == 1L, length(cfg$adhd_controls) == 1L,
          is.finite(cfg$adhd_cases), is.finite(cfg$adhd_controls),
          cfg$adhd_cases > 0, cfg$adhd_controls > 0)
rg <- read.delim(cfg$rg_summary, check.names=FALSE)
h2 <- read.delim(cfg$h2_summary, check.names=FALSE)
stopifnot(nrow(rg) == 22L, !anyDuplicated(rg$fenotipo),
          all(rg$status == "CONCLUIDO"), all(is.finite(rg$p)))
q <- p.adjust(rg$p, "BH")
stopifnot(max(abs(q - rg$p_FDR_BH_22)) < 1e-8)
if (is.null(cfg$selection)) stop("Set cfg$selection explicitly: all, explicit or ldsc_fdr")
selection <- cfg$selection
if (identical(selection, "all")) {
  selected <- rg
} else if (identical(selection, "explicit")) {
  phenotypes <- cfg$phenotypes
  if (!length(phenotypes) || anyNA(phenotypes) || anyDuplicated(phenotypes) ||
      !all(phenotypes %in% rg$fenotipo)) stop("Invalid explicit phenotype list")
  selected <- rg[match(phenotypes, rg$fenotipo), ]
} else if (identical(selection, "ldsc_fdr")) {
  selected <- rg[q < 0.05, ]
} else stop("selection must be all, explicit or ldsc_fdr")
if (!nrow(selected)) stop("No phenotype pairs selected")
idx <- match(selected$fenotipo, h2$fenotipo)
stopifnot(!anyNA(idx), !anyDuplicated(h2$fenotipo),
          all(h2$status[idx] == "CONCLUIDO"))
selected$intercepto_FA <- h2$intercepto[idx]
selected$sampling_correlation <- selected$intercepto_gencov /
  sqrt(selected$intercepto_FA * selected$intercepto_ADHD)
stopifnot(all(is.finite(selected$sampling_correlation)),
          all(abs(selected$sampling_correlation) < 1))
out <- cfg$prepared
if (dir.exists(out)) stop("Output already exists: ", out)
dir.create(out, recursive=TRUE)
write.table(selected, file.path(out, "selected_pairs.tsv"), sep="\t",
            quote=FALSE, row.names=FALSE, na="NA")
for (i in seq_len(nrow(selected))) {
  ph <- selected$fenotipo[i]
  m <- matrix(c(1, selected$sampling_correlation[i],
                selected$sampling_correlation[i], 1), 2)
  dimnames(m) <- list(c(ph, "ADHD"), c(ph, "ADHD"))
  write.table(m, file.path(out, paste0(ph, "_ADHD.overlap.tsv")),
              sep="\t", quote=FALSE, col.names=NA)
}
info <- data.frame(phenotype=c(selected$fenotipo, "ADHD"),
                   cases=NA_real_, controls=NA_real_,
                   filename=c(vapply(selected$fenotipo, function(ph)
                     gsub("{phenotype}", ph, cfg$fa_pattern, fixed=TRUE), character(1)),
                     cfg$adhd_sumstats))
info$cases[info$phenotype == "ADHD"] <- cfg$adhd_cases
info$controls[info$phenotype == "ADHD"] <- cfg$adhd_controls
write.table(info, file.path(out, "input.info.template.tsv"), sep="\t",
            quote=FALSE, row.names=FALSE, na="NA")
cat("Prepared", nrow(selected), "pairs. No LAVA analysis was executed.\n")
invisible(selected)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 1L) stop("Usage: Rscript prepare_lava_pairs.R CONFIG.R")
  prepare_lava(args[1])
}
