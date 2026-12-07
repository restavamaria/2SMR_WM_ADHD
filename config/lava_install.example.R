# Copy to config/local.install.R and choose a library path before installing.
cfg <- list(
  r_library=Sys.getenv("LAVA_R_LIBRARY", unset=path.expand("~/R/lava-0.1.5")),
  cran_repo="https://cloud.r-project.org",
  lava_repo="josefin-werme/LAVA",
  lava_ref="e729a245f7b6923967a96804fbf5246eadf2d6c6"
)
