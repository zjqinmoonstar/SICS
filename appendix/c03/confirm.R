# Usage: Rscript confirm.R OUTPUT_DIRECTORY [REPLICATIONS]
args <- commandArgs(TRUE)
stopifnot(length(args)%in%c(1L,2L))
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1L]),winslash="/"))
source(file.path(here,"frozen_functions.R"))
source(file.path(here,"base_engine.R"))
source(file.path(here,"engine.R"))
out <- args[1L]
n <- if(length(args)==2L)as.integer(args[2L]) else 1000L
stopifnot(is.finite(n),1L<=n,n<=1000L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dest <- file.path(out,c("replications.csv","summary.csv"))
stopifnot(!any(file.exists(dest)))
rows <- do.call(rbind,lapply(seq_len(n),function(r)blockdev2_replication(2026100000L+r,r)))
tab <- aggregate(target~design+method,rows,mean)
tab$target_pct <- 100*tab$target
tab$n <- n
write.csv(rows,dest[1L],row.names=FALSE)
write.csv(tab,dest[2L],row.names=FALSE)
print(tab)
