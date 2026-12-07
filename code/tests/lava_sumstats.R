this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- dirname(dirname(dirname(normalizePath(this_file))))
e <- new.env(); sys.source(file.path(root,"code","prepare_lava_sumstats.R"), e)
stopifnot(identical(sort(ls(e)), c("format_lava_sumstats","lava_columns","prepare_lava_sumstats")))
d <- data.frame(rs=c("rs1","rs2"), alt=c("a","C"), ref=c("g","T"),
  b=c(-0.2,0.3), p=c("0.05","1e-40"), nc=c(30,20), nu=c(70,60), n=c(100,80),
  odds=c(0.8,1.2), se=c(0.1,0.1), z=c(-2,3))
j <- list(columns=c(SNP="rs",A1="alt",A2="ref",BETA="b",P="p",N_CASE="nc",N_CONTROL="nu"),
  statistics="beta_p",sample_size=list(mode="case_control",definition="total"))
f <- e$format_lava_sumstats(d,j)
stopifnot(identical(f$N,c(100,80)), identical(f$BETA,d$b), identical(f$P,d$p),
  identical(f$A1,c("A","C")))
for (mode in c("z","beta_se","or_p")) {
  k <- j; k$statistics <- mode
  k$columns <- c(SNP="rs",A1="alt",A2="ref",Z="z",BETA="b",SE="se",OR="odds",P="p",N="n")
  k$sample_size <- list(mode="column",definition="total")
  ans <- e$format_lava_sumstats(d,k)
  if (mode=="or_p") stopifnot(identical(ans$OR,d$odds), !"BETA" %in% names(ans))
  else stopifnot(isTRUE(all.equal(ans$Z,c(-2,3))))
}
k <- j; k$sample_size <- list(mode="constant",definition="total",value=200)
stopifnot(all(e$format_lava_sumstats(d,k)$N==200))
fails <- function(expr) stopifnot(inherits(try(expr,silent=TRUE),"try-error"))
k$sample_size$definition <- "effective"; fails(e$format_lava_sumstats(d,k))
bad <- d; bad$rs[2] <- "rs1"; fails(e$format_lava_sumstats(bad,j))
bad <- d; bad$nc[1] <- -1; fails(e$format_lava_sumstats(bad,j))
bad <- d; bad$p[1] <- "-1e-400"; fails(e$format_lava_sumstats(bad,j))

# Real CSV -> TSV round trip, config loading and no-overwrite protection.
if (requireNamespace("data.table",quietly=TRUE)) {
tmp <- tempfile("lava-generic-"); dir.create(tmp)
write.csv(d, file.path(tmp,"input.csv"),row.names=FALSE,quote=FALSE)
j$input <- file.path(tmp,"input.csv"); j$output <- file.path(tmp,"output.tsv")
prep <- list(jobs=list(EXAMPLE=j))
config <- file.path(tmp,"config.R")
writeLines(c("prep <-",capture.output(dput(prep))),config)
report <- e$prepare_lava_sumstats(config)
got <- read.delim(j$output, colClasses="character")
stopifnot(identical(got$P,d$p), identical(as.numeric(got$N),c(100,80)),report$output_rows==2)
before <- tools::md5sum(j$output)
fails(e$prepare_lava_sumstats(config))
stopifnot(identical(before,tools::md5sum(j$output)))
cat("PASS: real file conversion and overwrite protection.\n")
} else cat("SKIP: file round trip requires data.table (installed on the server, absent locally).\n")
cat("PASS: source isolation, four statistic modes, three N modes and validation.\n")
