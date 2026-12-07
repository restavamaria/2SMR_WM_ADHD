# Reusable post-QC formatter. source() defines functions only.
# Rscript --vanilla prepare_lava_sumstats.R CONFIG.R [PHENOTYPE ...]
# No phenotype-specific paths, allele flipping, SNP filtering or N inference.
lava_columns <- function(job) {
  modes <- list(z="Z", beta_p=c("BETA","P"), or_p=c("OR","P"),
                beta_se=c("BETA","SE"))
  if (!job$statistics %in% names(modes)) stop("Unknown statistics mode")
  ncols <- switch(job$sample_size$mode, column="N", case_control=c("N_CASE","N_CONTROL"),
                  constant=character(), stop("Unknown sample-size mode"))
  required <- c("SNP","A1","A2", modes[[job$statistics]], ncols)
  if (is.null(names(job$columns)) || anyDuplicated(names(job$columns)) ||
      !all(required %in% names(job$columns)))
    stop("Missing/duplicated column mappings: ", paste(required, collapse=", "))
  mapped <- unlist(job$columns[required], use.names=FALSE)
  if (length(mapped)!=length(required) || anyNA(mapped) || any(!nzchar(mapped)) || anyDuplicated(mapped))
    stop("Each required field needs one distinct source column")
  setNames(as.character(mapped), required)
}

format_lava_sumstats <- function(d, job) {
  mapping <- lava_columns(job)
  if (!all(mapping %in% names(d))) stop("Mapped columns absent from input")
  if (!nrow(d)) stop("Empty summary statistics")
  x <- as.data.frame(d[, unname(mapping), drop=FALSE], stringsAsFactors=FALSE)
  names(x) <- names(mapping)
  num <- function(v, label) {
    y <- suppressWarnings(as.numeric(as.character(v)))
    if (any(!is.finite(y))) stop("Missing/non-finite numeric field: ", label)
    y
  }
  snp <- as.character(x$SNP)
  if (anyNA(snp) || any(!nzchar(snp)) || any(grepl("[[:space:]]", snp)) ||
      anyDuplicated(tolower(snp))) stop("Missing, invalid or duplicated SNP IDs")
  a1 <- toupper(as.character(x$A1)); a2 <- toupper(as.character(x$A2))
  if (anyNA(a1) || anyNA(a2) || any(!a1 %in% c("A","C","G","T")) ||
      any(!a2 %in% c("A","C","G","T")) || any(a1==a2))
    stop("Invalid SNP alleles; provide QCed biallelic SNPs")
  # Always require an explicit total-N declaration; do not convert effective N.
  if (!identical(job$sample_size$definition, "total"))
    stop("Confirm sample_size$definition='total'; effective N is not converted automatically")
  n <- switch(job$sample_size$mode,
    column=num(x$N, "N"),
    case_control={
      nc <- num(x$N_CASE, "N_CASE"); nu <- num(x$N_CONTROL, "N_CONTROL")
      if (any(nc<=0 | nu<=0 | nc!=floor(nc) | nu!=floor(nu))) stop("Invalid case/control counts")
      nc+nu
    },
    constant={
      value <- num(job$sample_size$value, "constant N")
      if (length(value)!=1L) stop("Provide one verified constant N")
      rep(value, nrow(x))
    })
  if (any(n<=2)) stop("N must exceed 2")
  out <- data.frame(SNP=snp, A1=a1, A2=a2, N=n, stringsAsFactors=FALSE)
  if (job$statistics == "z") out$Z <- num(x$Z, "Z")
  if (job$statistics == "beta_se") {
    se <- num(x$SE, "SE")
    if (any(se<=0)) stop("SE must be positive and on the same scale as BETA")
    out$Z <- num(x$BETA, "BETA")/se
    if (any(!is.finite(out$Z))) stop("Non-finite derived Z")
  }
  if (job$statistics %in% c("beta_p", "or_p")) {
    effect <- if (job$statistics=="beta_p") "BETA" else "OR"
    out[[effect]] <- num(x[[effect]], effect)
    if (effect=="OR" && any(out$OR<=0)) stop("OR must be positive")
    p <- num(x$P, "P")
    if (any(p<0 | p>1) || any(grepl("^\\s*-", as.character(x$P)))) stop("P outside [0,1]")
    if (any(p==0)) warning("Zero/underflow P retained; LAVA applies its minimum-P handling")
    out$P <- as.character(x$P) # keep tiny P strings and avoid numeric underflow
  }
  out
}

prepare_lava_sumstats <- function(config_file, phenotypes=NULL) {
  settings <- new.env(parent=baseenv())
  sys.source(config_file, envir=settings)
  if (!exists("prep", settings, inherits=FALSE)) stop("Config must define prep")
  prep <- settings$prep
  jobs <- prep$jobs
  if (!length(jobs) || is.null(names(jobs)) || any(!nzchar(names(jobs))) || anyDuplicated(names(jobs)))
    stop("Provide uniquely named prep$jobs")
  if (!is.null(phenotypes)) {
    if (anyDuplicated(phenotypes) || !all(phenotypes %in% names(jobs))) stop("Unknown/duplicated phenotype selection")
    jobs <- jobs[phenotypes]
  }
  if (!is.null(prep$r_library)) {
    old <- .libPaths(); on.exit(.libPaths(old, include.site=FALSE), add=TRUE)
    .libPaths(c(prep$r_library, .Library), include.site=FALSE)
  }
  if (!requireNamespace("data.table", quietly=TRUE)) stop("data.table is required")
  # Validate every selected job before writing the first file.
  outputs <- character()
  for (id in names(jobs)) {
    job <- jobs[[id]]; lava_columns(job)
    if (length(job$input)!=1L || !file.exists(job$input)) stop(id, ": missing input")
    if (length(job$output)!=1L || !nzchar(job$output)) stop(id, ": missing output")
    outputs <- c(outputs, job$output, paste0(job$output, c(".partial", ".qc.tsv")))
  }
  if (anyDuplicated(tolower(gsub("\\\\", "/", outputs)))) stop("Output paths overlap")
  if (any(file.exists(outputs))) stop("Existing output/partial/report; no files overwritten: ",
                                      paste(outputs[file.exists(outputs)], collapse=", "))
  reports <- list()
  for (id in names(jobs)) {
    job <- jobs[[id]]; mapping <- lava_columns(job)
    message("Preparing ", id)
    d <- data.table::fread(job$input, select=unname(mapping),
      colClasses="character", data.table=FALSE)
    out <- format_lava_sumstats(d, job)
    report <- data.frame(phenotype=id, source=normalizePath(job$input), output=job$output,
      input_rows=nrow(d), output_rows=nrow(out), N_min=min(out$N), N_max=max(out$N),
      N_mode=job$sample_size$mode, N_definition=job$sample_size$definition,
      statistics=job$statistics,
      mapping=paste(paste(names(mapping), mapping, sep="="), collapse=";"),
      stringsAsFactors=FALSE)
    dir.create(dirname(job$output), recursive=TRUE, showWarnings=FALSE)
    data.table::fwrite(out, paste0(job$output, ".partial"), sep="\t", quote=FALSE, na="NA")
    if (!file.rename(paste0(job$output, ".partial"), job$output)) stop("Cannot publish ", job$output)
    write.table(report, paste0(job$output, ".qc.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
    reports[[id]] <- report
    print(report)
    rm(d, out); gc()
  }
  message("Preparation complete. Originals unchanged; no LAVA analysis executed.")
  invisible(do.call(rbind, reports))
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (!length(args)) stop("Usage: Rscript prepare_lava_sumstats.R CONFIG.R [PHENOTYPE ...]")
  prepare_lava_sumstats(args[1], if (length(args)>1L) args[-1] else NULL)
}
