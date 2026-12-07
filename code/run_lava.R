# Usage: Rscript run_lava.R /absolute/path/lava_config.R [--check-only|--finalize-checkpoint]
# Config must define cfg (see code/lava_config.R).
# Count each locus once within each WM-ADHD pair if either phenotype returned
# a univariate test. Include nonsignificant tests and one-phenotype loci.
lava_univariate_correction <- function(u, pairs=unique(u$FA)) {
  required <- c("FA", "LOC", "phen", "p")
  if (!is.data.frame(u) || !all(required %in% names(u)))
    stop("Univariate results require FA, LOC, phen and p")
  if (anyNA(u[required[1:3]]) || anyDuplicated(u[c("FA", "LOC", "phen")]))
    stop("Missing or duplicated univariate identifiers")
  if (!is.numeric(u$p) || any(!is.na(u$p) & (!is.finite(u$p) | u$p < 0 | u$p > 1)))
    stop("Univariate p-values must be numeric and in [0,1], or NA")
  if (anyNA(pairs) || anyDuplicated(pairs) || !all(u$FA %in% pairs) ||
      any(!u$phen %in% c(pairs, "ADHD")) ||
      any(u$phen != u$FA & u$phen != "ADHD"))
    stop("Unexpected or duplicated phenotype pairs")
  u$n_loci_tested_pair <- integer(nrow(u))
  u$univ_threshold_pair <- u$p_bonferroni_pair <- rep(NA_real_, nrow(u))
  u$significant_univariate_pair <- rep(NA, nrow(u))
  u$eligible_bivariate_pair <- rep(FALSE, nrow(u))
  thresholds <- lapply(pairs, function(ph) {
    idx <- which(u$FA == ph)
    n <- length(unique(u$LOC[idx]))
    threshold <- if (n) 0.05/n else NA_real_
    valid <- idx[is.finite(u$p[idx])]
    u$n_loci_tested_pair[idx] <<- n
    u$univ_threshold_pair[idx] <<- threshold
    u$p_bonferroni_pair[valid] <<- pmin(1, u$p[valid]*n)
    u$significant_univariate_pair[valid] <<- u$p[valid] < threshold
    passed <- valid[u$significant_univariate_pair[valid]]
    fa_loci <- u$LOC[passed[u$phen[passed] == ph]]
    adhd_loci <- u$LOC[passed[u$phen[passed] == "ADHD"]]
    eligible <- intersect(fa_loci, adhd_loci)
    u$eligible_bivariate_pair[idx] <<- u$LOC[idx] %in% eligible
    data.frame(FA=ph, n_loci_tested=n, n_univariate_results=length(idx),
      univ_threshold=threshold, n_passing_FA=length(fa_loci),
      n_passing_ADHD=length(adhd_loci), n_eligible_bivariate=length(eligible))
  })
  list(univariate=u, thresholds=do.call(rbind, thresholds))
}

lava_validate_selection <- function(cfg, sel) {
  if (identical(cfg$selection, "explicit")) {
    expected <- cfg$phenotypes
    if (!length(expected) || anyNA(expected) || anyDuplicated(expected) ||
        !"fenotipo" %in% names(sel) || anyDuplicated(sel$fenotipo) ||
        !setequal(sel$fenotipo, expected))
      stop("Prepared pairs differ from the explicit configuration. ",
           "Regenerate inputs with the current preparer; do not run this selection.")
  }
  invisible(TRUE)
}

run_lava <- function(config_file, check_only=FALSE, finalize_checkpoint=FALSE) {
if (isTRUE(check_only) && isTRUE(finalize_checkpoint))
  stop("Choose either check-only or checkpoint finalization")
source(config_file, local=TRUE)
if (!exists("cfg")) stop("Config must define cfg")
if (!is.null(cfg$r_library)) {
  old_libs <- .libPaths()
  on.exit(.libPaths(old_libs, include.site=FALSE), add=TRUE)
  .libPaths(c(path.expand(cfg$r_library), .Library), include.site=FALSE)
}

# run.univ() conditionally includes binary-trait columns (h2.latent and
# ascertained). If a phenotype is unavailable at one locus, result schemas can
# therefore differ across loci. Bind the union of columns instead of requiring
# every per-locus data frame to have an identical schema.
rbind_fill <- function(parts, label) {
  if (!is.list(parts)) stop(label, " checkpoint component is not a list")
  parts <- Filter(function(x) !is.null(x) && NROW(x) > 0L, parts)
  if (!length(parts)) return(NULL)
  if (!all(vapply(parts, is.data.frame, logical(1))))
    stop(label, " contains a non-data-frame result")
  if (any(vapply(parts, function(x) anyDuplicated(names(x)) > 0L, logical(1))))
    stop(label, " contains duplicated column names")
  columns <- unique(unlist(lapply(parts, names), use.names=FALSE))
  parts <- lapply(parts, function(x) {
    missing <- setdiff(columns, names(x))
    if (length(missing)) x[missing] <- NA
    x[columns]
  })
  combined <- do.call(rbind, parts)
  rownames(combined) <- NULL
  combined
}

write_tsv <- function(x, name) {
  target <- file.path(cfg$output, name)
  temporary <- tempfile(paste0(".", name, "."), tmpdir=cfg$output)
  on.exit(unlink(temporary), add=TRUE)
  write.table(x, temporary, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
  if (!file.rename(temporary, target)) {
    if (!file.copy(temporary, target, overwrite=TRUE))
      stop("Could not publish result: ", target)
    unlink(temporary)
  }
  invisible(target)
}

finalize_results <- function(all_u, all_b, audit, family_n, from_checkpoint=FALSE) {
  audit_table <- rbind_fill(audit, "audit")
  if (is.null(audit_table)) stop("No locus audit records available")
  if (!all(c("FA", "LOC", "status") %in% names(audit_table)))
    stop("Audit records lack FA, LOC or status")
  if (nrow(audit_table) != family_n || anyDuplicated(paste(audit_table$FA, audit_table$LOC)))
    stop("Checkpoint is incomplete or has duplicated pair-locus records: expected ",
         family_n, ", found ", nrow(audit_table), ". No final tables were written.")
  if (any(audit_table$status %in% c("NOT_PROCESSED", "UNIVARIATE_PENDING")))
    stop("Checkpoint still has pending analyses. No final tables were written.")

  u <- rbind_fill(all_u, "univ")
  if (is.null(u)) stop("No usable loci; inspect reference, sumstats and console log")
  corrected <- lava_univariate_correction(u, unique(audit_table$FA))
  u <- corrected$univariate
  b <- rbind_fill(all_b, "bivar")
  eligible <- unique(u[u$eligible_bivariate_pair, c("FA", "LOC")])
  eligible_keys <- paste(eligible$FA, eligible$LOC)
  b_keys <- if (is.null(b)) character() else paste(b$FA, b$LOC)
  if (anyDuplicated(b_keys) || !setequal(eligible_keys, b_keys))
    stop("Bivariate results do not match pairwise univariate eligibility. ",
         "Recompute missing eligible tests or review unexpected tests; no final tables were written.")
  write_tsv(u, "univariate.tsv")
  write_tsv(corrected$thresholds, "univariate_thresholds.tsv")

  if (!is.null(b)) {
    if (!"p" %in% names(b)) stop("Bivariate results lack p")
    valid <- is.finite(b$p)
    b$p_bonferroni_planned <- NA_real_
    b$p_bonferroni_planned[valid] <- p.adjust(b$p[valid], "bonferroni", n=family_n)
    b$significant_primary <- b$p_bonferroni_planned < 0.05
    write_tsv(b, "bivariate.tsv")
  }
  write_tsv(audit_table, "locus_status.tsv")

  if (any(audit_table$status %in% c("ERROR", "UNIVARIATE_UNAVAILABLE",
                                  "BIVARIATE_NA", "BIVARIATE_UNAVAILABLE")))
    stop("Run requires review: see locus_status.tsv; no completion marker written")
  marker <- if (isTRUE(from_checkpoint))
    "Finished from complete checkpoint; review locus exclusions and warnings before interpretation."
  else "Finished; review locus exclusions and warnings before interpretation."
  writeLines(marker, file.path(cfg$output, "finished.txt"))
  invisible(cfg$output)
}

if (isTRUE(finalize_checkpoint)) {
  if (length(cfg$output) != 1L || !dir.exists(cfg$output))
    stop("Configured output directory does not exist")
  checkpoint_file <- file.path(cfg$output, "checkpoint.rds")
  threshold_file <- file.path(cfg$output, "thresholds.tsv")
  if (!file.exists(checkpoint_file) || !file.exists(threshold_file))
    stop("checkpoint.rds or thresholds.tsv is missing from the output directory")
  thresholds <- read.delim(threshold_file, check.names=FALSE)
  if (nrow(thresholds) != 1L || !"planned_tests" %in% names(thresholds) ||
      !is.finite(thresholds$planned_tests) || thresholds$planned_tests < 1 ||
      thresholds$planned_tests != floor(thresholds$planned_tests))
    stop("Invalid planned_tests in thresholds.tsv")
  checkpoint <- readRDS(checkpoint_file)
  if (!is.list(checkpoint) || !all(c("univ", "bivar", "audit") %in% names(checkpoint)))
    stop("Unexpected checkpoint structure")
  result <- finalize_results(checkpoint$univ, checkpoint$bivar, checkpoint$audit,
                             as.integer(thresholds$planned_tests), from_checkpoint=TRUE)
  message("Final tables recovered from the complete checkpoint; no loci were recomputed.")
  return(invisible(result))
}

required <- c("prepared", "input_info", "ref_prefix", "loci", "output",
              "reference_build", "loci_build", "seed")
stopifnot(all(required %in% names(cfg)))
if (cfg$reference_build == "PREENCHER" || cfg$loci_build != cfg$reference_build)
  stop("Confirm matching reference and locus genome builds in config")
if (!requireNamespace("LAVA", quietly=TRUE)) stop("Install LAVA on the server first")
if (utils::packageVersion("LAVA") < "0.1.5") stop("LAVA >= 0.1.5 required")
info <- read.delim(cfg$input_info, check.names=FALSE)
sel <- read.delim(file.path(cfg$prepared, "selected_pairs.tsv"), check.names=FALSE)
lava_validate_selection(cfg, sel)
stopifnot(!anyDuplicated(info$phenotype), !anyDuplicated(sel$fenotipo),
          all(c(sel$fenotipo, "ADHD") %in% info$phenotype))
info <- info[match(c(sel$fenotipo, "ADHD"), info$phenotype), ]
if (any(!file.exists(info$filename))) stop("Missing summary statistics: ",
  paste(info$filename[!file.exists(info$filename)], collapse=", "))
checks <- lapply(seq_len(nrow(info)), function(i) {
  file <- info$filename[i]
  if (file.access(file, 4)!=0L || file.info(file)$size<=0) stop("Unreadable/empty input: ", file)
  peek <- read.delim(file, nrows=2, check.names=FALSE, colClasses="character")
  if (!all(c("SNP","A1","A2","N","BETA","P") %in% names(peek)) || !nrow(peek))
    stop("Expected formatted SNP/A1/A2/N/BETA/P input: ", file)
  report <- read.delim(paste0(file, ".qc.tsv"), check.names=FALSE)
  stopifnot(nrow(report)==1L, report$input_rows==report$output_rows,
            report$output_rows>0, report$N_min>2, report$N_max>=report$N_min,
            report$N_definition=="total", report$output==file)
  data.frame(phenotype=info$phenotype[i], SNPs=report$output_rows,
             N_min=report$N_min, N_max=report$N_max)
})
adhd <- info[info$phenotype == "ADHD", ]
if (!is.finite(adhd$cases) || !is.finite(adhd$controls) ||
    adhd$cases <= 0 || adhd$controls <= 0)
  stop("Provide verified case/control counts for this ADHD GWAS")
if (!is.null(cfg$adhd_cases) && !is.null(cfg$adhd_controls)) {
  if (adhd$cases != cfg$adhd_cases || adhd$controls != cfg$adhd_controls ||
      adhd$filename != cfg$adhd_sumstats)
    stop("ADHD metadata in input.info differs from config; update input.info")
}
fa <- info[info$phenotype != "ADHD", ]
stopifnot(all(is.na(fa$cases)), all(is.na(fa$controls)))
loci <- LAVA::read.loci(cfg$loci)
stopifnot(nrow(loci) > 0L, !anyDuplicated(loci$LOC),
          all(loci$CHR %in% 1:22), all(loci$START <= loci$STOP))
# Require all reference chromosomes before creating a result directory.
plink <- all(file.exists(paste0(cfg$ref_prefix, c(".bed", ".bim", ".fam"))))
binary <- all(file.exists(paste0(cfg$ref_prefix, ".bcor")),
              file.exists(paste0(cfg$ref_prefix, ".info")))
split_binary <- all(vapply(unique(loci$CHR), function(ch)
  all(file.exists(paste0(cfg$ref_prefix, "_chr", ch, c(".bcor", ".info")))), logical(1)))
if (!plink && !binary && !split_binary) stop("LD reference missing/incomplete")
overlap <- lapply(sel$fenotipo, function(ph) {
  p <- file.path(cfg$prepared, paste0(ph, "_ADHD.overlap.tsv"))
  m <- as.matrix(read.delim(p, row.names=1, check.names=FALSE))
  stopifnot(identical(rownames(m), c(ph, "ADHD")),
            identical(colnames(m), c(ph, "ADHD")), all(is.finite(m)),
            isTRUE(all.equal(m, t(m))), all(diag(m) == 1),
            min(eigen(m, symmetric=TRUE)$values) > 0)
  p
})
if (dir.exists(cfg$output)) stop("Output exists; use a new output directory")
if (isTRUE(check_only)) {
  print(do.call(rbind, checks), row.names=FALSE)
  cat("LAVA:", as.character(utils::packageVersion("LAVA")),
      "\nPairs:", nrow(sel), "\nLoci:", nrow(loci),
      "\nUnivariate threshold: 0.05 / loci tested within each pair (determined after univariate analysis)",
      "\nBivariate Bonferroni threshold:", 0.05/(nrow(sel)*nrow(loci)), "\n")
  message("Preflight passed: inputs, reports, loci, reference filenames and overlap matrices checked.",
          " No summary harmonization, LD loading or genetic analysis performed.")
  return(invisible(do.call(rbind, checks)))
}
dir.create(cfg$output, recursive=TRUE)
capture.output(sessionInfo(), file=file.path(cfg$output, "sessionInfo.txt"))
file.copy(config_file, file.path(cfg$output, "config.used.R"))
saveRDS(cfg, file.path(cfg$output, "config.resolved.rds"))
write_tsv(info, "input.info.used.tsv")
write_tsv(sel, "selected_pairs.used.tsv")
write_tsv(loci, "loci.used.tsv")
# The existing bivariate correction retains all planned pairs x loci.
# Univariate thresholds are determined separately after each pair's first pass.
family_n <- nrow(sel) * nrow(loci)
write_tsv(data.frame(loci=nrow(loci), pairs=nrow(sel), planned_tests=family_n,
  univ_threshold=NA_real_, univ_correction="pairwise_all_tested_loci",
  bivar_threshold=0.05/family_n), "thresholds.tsv")
all_u <- all_b <- list()
audit <- list()
checkpoint <- function() saveRDS(list(univ=all_u, bivar=all_b, audit=audit),
                                file.path(cfg$output, "checkpoint.rds"))
for (j in seq_len(nrow(sel))) {
  ph <- sel$fenotipo[j]
  pair <- c(ph, "ADHD")
  input <- LAVA::process.input(cfg$input_info, overlap[[j]], cfg$ref_prefix, phenos=pair)
  file.copy(overlap[[j]], file.path(cfg$output, basename(overlap[[j]])))
  pair_u <- list()
  audit_offset <- length(audit)
  for (i in seq_len(nrow(loci))) {
    set.seed(as.integer(cfg$seed + (j-1L)*nrow(loci) + i))
    message(ph, " locus ", i, "/", nrow(loci))
    status <- "NOT_PROCESSED"; detail <- character()
    meta <- data.frame(FA=ph, LOC=loci$LOC[i], CHR=loci$CHR[i],
                       START=loci$START[i], STOP=loci$STOP[i])
    result <- tryCatch(withCallingHandlers({
      loc <- LAVA::process.locus(loci[i, ], input)
      if (is.null(loc)) {
        status <- "LOCUS_UNAVAILABLE"
      } else {
        u <- LAVA::run.univ(loc)
        if (!is.null(u) && nrow(u)) {
          pair_u[[length(pair_u)+1L]] <- cbind(meta, u)
          all_u[[length(all_u)+1L]] <- cbind(meta, u)
          status <- "UNIVARIATE_PENDING"
        } else status <- "UNIVARIATE_UNAVAILABLE"
      }
      NULL
    }, warning=function(w) { detail <<- c(detail, conditionMessage(w)) }),
      error=function(e) { status <<- "ERROR"; detail <<- c(detail, conditionMessage(e)); NULL })
    audit[[length(audit)+1L]] <- cbind(meta, status=status,
      detail=paste(gsub("[\t\r\n]", " ", detail), collapse=" | "))
    # Checkpoint after each locus; partial results are not final.
    checkpoint()
  }
  # Complete the denominator before selecting any bivariate tests. Reprocess
  # only eligible loci, avoiding retention of thousands of LD matrices in RAM.
  pair_table <- rbind_fill(pair_u, "pair univ")
  eligible <- if (is.null(pair_table)) character() else {
    corrected <- lava_univariate_correction(pair_table, ph)
    print(corrected$thresholds, row.names=FALSE)
    unique(corrected$univariate$LOC[corrected$univariate$eligible_bivariate_pair])
  }
  for (i in seq_len(nrow(loci))) {
    k <- audit_offset+i
    if (audit[[k]]$status != "UNIVARIATE_PENDING") next
    if (!loci$LOC[i] %in% eligible) {
      audit[[k]]$status <- "UNIVARIATE_FILTER"
    } else {
      set.seed(as.integer(cfg$seed + (j-1L)*nrow(loci) + i))
      message(ph, " bivariate locus ", loci$LOC[i])
      status <- "BIVARIATE_UNAVAILABLE"; detail <- character()
      meta <- audit[[k]][c("FA", "LOC", "CHR", "START", "STOP")]
      tryCatch(withCallingHandlers({
        loc <- LAVA::process.locus(loci[i, ], input)
        if (!is.null(loc)) {
          b <- LAVA::run.bivar(loc, phenos=pair)
          if (!is.null(b) && nrow(b)) {
            all_b[[length(all_b)+1L]] <- cbind(meta, b)
            status <- if (all(is.finite(b$p))) "TESTED" else "BIVARIATE_NA"
          }
        }
      }, warning=function(w) { detail <<- c(detail, conditionMessage(w)) }),
      error=function(e) { status <<- "ERROR"; detail <<- c(detail, conditionMessage(e)) })
      audit[[k]]$status <- status
      audit[[k]]$detail <- paste(Filter(nzchar, c(audit[[k]]$detail,
        gsub("[\t\r\n]", " ", detail))), collapse=" | ")
      checkpoint()
    }
  }
  checkpoint()
  rm(input); gc()
}
finalize_results(all_u, all_b, audit, family_n)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (!length(args) || length(args)>2L ||
      (length(args)==2L && !args[2] %in% c("--check-only", "--finalize-checkpoint")))
    stop("Usage: Rscript run_lava.R CONFIG.R [--check-only|--finalize-checkpoint]")
  mode <- if (length(args)==2L) args[2] else ""
  run_lava(args[1], check_only=mode=="--check-only",
           finalize_checkpoint=mode=="--finalize-checkpoint")
}
