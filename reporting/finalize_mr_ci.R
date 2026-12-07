# Complete MR-Egger t intervals without altering the reported p-values.
# Usage: Rscript reporting/finalize_mr_ci.R INPUT.csv NEW_OUTPUT.csv
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Expected INPUT.csv NEW_OUTPUT.csv")
if (file.exists(args[2])) stop("Output exists")
d <- read.csv(args[1], check.names=FALSE, na.strings=c("", "NA"))
idx <- which(d$method=="MR-Egger" & !is.na(d$p))
if (any(d$n[idx] <= 2 | !is.finite(d$se[idx]))) stop("Invalid MR-Egger degrees of freedom/SE")
critical <- qt(.975, df=d$n[idx]-2)
d$lo[idx] <- d$b[idx]-critical*d$se[idx]
d$hi[idx] <- d$b[idx]+critical*d$se[idx]
write.csv(d,args[2],row.names=FALSE,na="NA",fileEncoding="UTF-8")
cat("Completed",length(idx),"MR-Egger intervals; all other values retained.\n")
