this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- dirname(dirname(normalizePath(this_file)))
e <- new.env(); sys.source(file.path(root, "run_lava.R"), e)
stopifnot(identical(sort(ls(e)), c("lava_univariate_correction", "lava_validate_selection", "run_lava")))

# Reproduce the LAVA schema variation: binary-trait columns are absent from one
# per-locus univariate result. Finalization must fill them with NA, not fail rbind.
out <- tempfile("lava-checkpoint-"); dir.create(out)
write.table(data.frame(loci=1L, pairs=2L, planned_tests=2L,
  univ_threshold=0.05, bivar_threshold=0.025), file.path(out, "thresholds.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
state <- list(
  univ=list(
    data.frame(FA="A", LOC=1L, phen="A", h2.obs=0.1, p=0.01),
    data.frame(FA="A", LOC=1L, phen="ADHD", h2.obs=0.2,
      h2.latent=0.3, ascertained=FALSE, p=0.02),
    data.frame(FA="B", LOC=1L, phen="ADHD", h2.obs=0.2,
      h2.latent=0.3, ascertained=FALSE, p=0.02)),
  bivar=list(data.frame(FA="A", LOC=1L, phen1="A", phen2="ADHD",
    rho=-0.2, p=0.01)),
  audit=list(
    data.frame(FA="A", LOC=1L, status="TESTED", detail=""),
    data.frame(FA="B", LOC=1L, status="UNIVARIATE_FILTER", detail="")))
saveRDS(state, file.path(out, "checkpoint.rds"))
config <- tempfile(fileext=".R")
writeLines(c("cfg <-", capture.output(dput(list(output=out)))), config)
e$run_lava(config, finalize_checkpoint=TRUE)

u <- read.delim(file.path(out, "univariate.tsv"), check.names=FALSE)
b <- read.delim(file.path(out, "bivariate.tsv"), check.names=FALSE)
a <- read.delim(file.path(out, "locus_status.tsv"), check.names=FALSE)
stopifnot(nrow(u)==3L, all(c("h2.latent", "ascertained") %in% names(u)),
          is.na(u$h2.latent[1]), b$p_bonferroni_planned==0.02,
          all(u$n_loci_tested_pair==1L),
          nrow(a)==2L, file.exists(file.path(out, "finished.txt")))

incomplete <- tempfile("lava-checkpoint-incomplete-"); dir.create(incomplete)
write.table(data.frame(planned_tests=2L), file.path(incomplete, "thresholds.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
partial <- state; partial$audit <- partial$audit[1]
saveRDS(partial, file.path(incomplete, "checkpoint.rds"))
partial_config <- tempfile(fileext=".R")
writeLines(c("cfg <-", capture.output(dput(list(output=incomplete)))), partial_config)
failed <- try(e$run_lava(partial_config, finalize_checkpoint=TRUE), silent=TRUE)
stopifnot(inherits(failed, "try-error"),
          !file.exists(file.path(incomplete, "univariate.tsv")),
          !file.exists(file.path(incomplete, "finished.txt")))
cat("PASS: heterogeneous LAVA columns finalized from checkpoint without recomputation.\n")
cat("PASS: incomplete checkpoints are not published as final results.\n")

# All loci may have been visited while bivariate selection is still pending.
pending <- tempfile("lava-checkpoint-pending-"); dir.create(pending)
file.copy(file.path(out, "thresholds.tsv"), file.path(pending, "thresholds.tsv"))
state$audit[[1]]$status <- "UNIVARIATE_PENDING"
saveRDS(state, file.path(pending, "checkpoint.rds"))
pending_config <- tempfile(fileext=".R")
writeLines(c("cfg <-", capture.output(dput(list(output=pending)))), pending_config)
failed <- try(e$run_lava(pending_config, finalize_checkpoint=TRUE), silent=TRUE)
stopifnot(inherits(failed, "try-error"),
          !file.exists(file.path(pending, "univariate.tsv")),
          !file.exists(file.path(pending, "finished.txt")))
cat("PASS: pending bivariate selection cannot be finalized.\n")
