# source() only defines this function. No installation occurs until called.
# CLI: Rscript --vanilla install_lava.R /absolute/path/lava_install_config.R
install_lava <- function(config_file, check_only=FALSE) {
  source(config_file, local=TRUE)
  stopifnot(exists("cfg", inherits=FALSE),
    all(c("r_library", "cran_repo", "lava_repo", "lava_ref") %in% names(cfg)))
  if (getRversion() < "3.5.0") stop("LAVA requires R >= 3.5.0")
  # Shared use requires read/search access; group ownership/ACLs are managed
  # separately after inspecting the server. Do not chmod/chown existing files.
  old_umask <- Sys.umask("0022")
  on.exit(Sys.umask(old_umask), add=TRUE)
  dir.create(cfg$r_library, recursive=TRUE, showWarnings=FALSE)
  lib <- normalizePath(cfg$r_library, mustWork=TRUE)
  if (file.access(lib, 2) != 0L) stop("Library is not writable: ", lib)
  old_libs <- .libPaths()
  old_options <- options(repos=c(CRAN=cfg$cran_repo), timeout=max(600, getOption("timeout")))
  on.exit({ .libPaths(old_libs, include.site=FALSE); options(old_options) }, add=TRUE)
  # Do not silently depend on packages installed in the installer's personal library.
  .libPaths(c(lib, .Library), include.site=FALSE)
  private_loaded <- vapply(loadedNamespaces(), function(pkg) {
    # base is built into R and has no ordinary namespace "path" metadata.
    if (identical(pkg, "base")) return(FALSE)
    p <- normalizePath(getNamespaceInfo(asNamespace(pkg), "path"), winslash="/", mustWork=TRUE)
    roots <- normalizePath(c(lib, .Library), winslash="/", mustWork=TRUE)
    !any(startsWith(paste0(p, "/"), paste0(roots, "/")))
  }, logical(1))
  if (any(private_loaded)) stop("Packages already loaded outside shared/system libraries: ",
    paste(names(private_loaded)[private_loaded], collapse=", "),
    ". Run the installer using Rscript --vanilla in a fresh process.")
  message("R: ", R.version.string, "\nLibrary: ", lib)
  if (isTRUE(check_only)) {
    message("Preflight passed; no packages downloaded or installed.")
    return(invisible(lib))
  }
  existing <- suppressWarnings(tryCatch(utils::packageDescription("LAVA", lib.loc=lib), error=function(e) NULL))
  same <- is.list(existing) && identical(existing$RemoteSha, cfg$lava_ref)
  if (!same) {
    if (!requireNamespace("remotes", quietly=TRUE))
      utils::install.packages("remotes", lib=lib)
    if (!requireNamespace("remotes", quietly=TRUE)) stop("Could not install/load remotes")
    remotes::install_github(paste0(cfg$lava_repo, "@", cfg$lava_ref),
      lib=lib, dependencies=NA, upgrade="never", build_vignettes=FALSE)
  }
  desc <- utils::packageDescription("LAVA", lib.loc=lib)
  if (!is.list(desc) || !identical(desc$RemoteSha, cfg$lava_ref))
    stop("Installation did not produce the configured LAVA commit")
  # Smoke check in a fresh R process: avoids an older namespace cached by source().
  check <- tempfile(fileext=".R")
  on.exit(unlink(check), add=TRUE)
  writeLines(c(paste0(".libPaths(", paste(capture.output(dput(.libPaths())), collapse=""), ", include.site=FALSE)"),
    "library(LAVA)", "stopifnot(packageVersion('LAVA') >= '0.1.5')",
    "stopifnot(is.function(LAVA::process.input), is.function(LAVA::run.bivar))",
    "print(packageVersion('LAVA')); print(find.package('LAVA'))"), check)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(rscript, c("--vanilla", shQuote(check)))
  if (status != 0L) stop("LAVA installed but failed the loading check")
  capture.output(list(R=R.version.string, library=lib, package=desc),
                 file=file.path(lib, "LAVA-install-record.txt"))
  message("LAVA installation verified. No genetic analysis was executed.")
  invisible(lib)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 1L) stop("Usage: Rscript install_lava.R CONFIG.R")
  install_lava(args[1])
}
