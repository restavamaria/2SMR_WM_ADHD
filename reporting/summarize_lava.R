# Publication reporting added after the two LAVA batches; no LAVA rerun.
# Usage: Rscript reporting/summarize_lava.R RUN7_DIR RUN15_DIR NEW_OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Expected RUN7_DIR RUN15_DIR NEW_OUTPUT_DIR")
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- dirname(dirname(normalizePath(this_file)))
source(file.path(root, "code", "run_lava.R"))
traits <- c("avgFA","ACR","ALIC","BCC","CGC","CGH","CST","EC","FX","FXST",
            "GCC","IFO","PCR","PLIC","PTR","RLIC","SCC","SCR","SFO","SLF","SS","UNC")
files <- unlist(lapply(args[1:2], function(d)
  file.path(d, c("univariate.tsv", "bivariate.tsv"))))
if (!all(file.exists(files))) stop("Missing batch result files")
if (file.exists(args[3])) stop("Output already exists; choose a new directory")
bind_union <- function(xs) {
  cols <- unique(unlist(lapply(xs, names)))
  do.call(rbind, lapply(xs, function(x) { x[setdiff(cols,names(x))] <- NA; x[cols] }))
}
u <- bind_union(lapply(files[c(1,3)], read.delim, check.names=FALSE))
b <- bind_union(lapply(files[c(2,4)], read.delim, check.names=FALSE))
if (!setequal(unique(u$FA), traits)) stop("Expected all 22 FA phenotypes")
corrected <- lava_univariate_correction(u, traits)
u <- corrected$univariate
summary <- corrected$thresholds
key <- function(x) paste(x$FA, x$LOC, sep=":")
eligible <- unique(u[u$eligible_bivariate_pair, c("FA","LOC")])
if (anyDuplicated(key(b)) || !setequal(key(eligible), key(b)))
  stop("Bivariate results do not match eligible pair-locus tests; investigate missing/extra tests")
if (any(!is.finite(b$p) | b$p < 0 | b$p > 1))
  stop("Invalid bivariate p-value; do not reduce the denominator by dropping failed tests")
family <- nrow(eligible)
if (!family) stop("No eligible tests")
b <- b[order(match(b$FA, traits), b$LOC),
       setdiff(names(b), c("p_bonferroni_planned","significant_primary")), drop=FALSE]
b$n_eligible_tests_all_22 <- family
b$p_bonferroni_eligible_all_22 <- pmin(1, family*b$p)
b$p_bonferroni_all_22x2495 <- pmin(1, 22*2495*b$p)
b$significant_eligible_all_22 <- b$p_bonferroni_eligible_all_22 < .05
b$significant_all_22x2495 <- b$p_bonferroni_all_22x2495 < .05
summary$fixed_univariate_threshold <- .05/2495
summary$n_eligible_fixed_2495 <- vapply(traits, function(ph) {
  part <- u[u$FA==ph & is.finite(u$p) & u$p < .05/2495, ]
  length(intersect(part$LOC[part$phen==ph], part$LOC[part$phen=="ADHD"]))
}, integer(1))
fixed_keys <- unlist(lapply(traits, function(ph) {
  part <- u[u$FA==ph & is.finite(u$p) & u$p < .05/2495, ]
  loci <- intersect(part$LOC[part$phen==ph], part$LOC[part$phen=="ADHD"])
  if (length(loci)) paste(ph, loci, sep=":") else character()
}))
dir.create(args[3], recursive=TRUE)
write_tsv <- function(x, name) write.table(x, file.path(args[3],name), sep="\t",
  row.names=FALSE, quote=FALSE, na="NA")
write_tsv(summary, "lava_univariate_summary.tsv")
write_tsv(b, "lava_bivariate_all22.tsv")
write_tsv(data.frame(source=normalizePath(files), md5=unname(tools::md5sum(files))), "source_checksums.tsv")
audit <- data.frame(univariate_rows=nrow(u), eligible_pair_locus_tests=family,
  distinct_loci=length(unique(b$LOC)), FA_phenotypes_with_bivariate=length(unique(b$FA)),
  nominal_bivariate=sum(b$p < .05), significant_eligible=sum(b$significant_eligible_all_22),
  significant_all_planned=sum(b$significant_all_22x2495),
  fixed_univariate_selects_same_tests=setequal(fixed_keys,key(eligible)))
write_tsv(audit, "audit.tsv")
capture.output(sessionInfo(), file=file.path(args[3], "sessionInfo.txt"))
print(audit)
