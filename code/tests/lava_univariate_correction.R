this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
code <- dirname(dirname(normalizePath(this_file)))
e <- new.env(); sys.source(file.path(code, "run_lava.R"), e)

# A: three tested loci, including a nonsignificant single-phenotype locus.
# B: one tested locus. Sharing locus IDs across pairs must not pool the families.
u <- data.frame(FA=c("A","A","A","A","A","B","B"),
  LOC=c(1,1,2,3,3,1,1), phen=c("A","ADHD","A","A","ADHD","B","ADHD"),
  p=c(.01,.01,.9,.02,.02,.02,.02), h2.latent=NA_real_)
r <- e$lava_univariate_correction(u, c("A","B","C"))
stopifnot(identical(r$thresholds$n_loci_tested, c(3L,1L,0L)),
          identical(r$thresholds$n_univariate_results, c(5L,2L,0L)),
          is.na(r$thresholds$univ_threshold[3]),
          all(r$univariate$p_bonferroni_pair==c(.03,.03,1,.06,.06,.02,.02)),
          identical(r$univariate$eligible_bivariate_pair,
                    c(TRUE,TRUE,FALSE,FALSE,FALSE,TRUE,TRUE)))
# A returned NA test still counts toward the locus family, but cannot pass.
u$p[3] <- NA_real_
r <- e$lava_univariate_correction(u)
stopifnot(r$thresholds$n_loci_tested[1]==3L,
          is.na(r$univariate$significant_univariate_pair[3]))
bad <- rbind(u,u[1,])
stopifnot(inherits(try(e$lava_univariate_correction(bad),silent=TRUE),"try-error"))
u$p[1] <- 1.1
stopifnot(inherits(try(e$lava_univariate_correction(u),silent=TRUE),"try-error"))
cat("PASS: separate pairs, all tested loci, single-trait loci, NA fields and eligibility.\n")
