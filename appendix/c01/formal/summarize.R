# Usage: Rscript appendix/c01/formal/summarize.R OUT_DIR [SUMMARY_CSV]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(1L,2L))
root <- normalizePath(args[[1]],winslash="/",mustWork=TRUE)
p <- c(160L,380L,390L,398L,402L,410L,450L,500L)
ps <- rep(p,each=200)
reps <- rep(seq_len(200L),times=length(p))
infiles <- file.path(root,sprintf("p%d_%03d.csv",ps,reps))
missing <- infiles[!file.exists(infiles)]
if(length(missing)) stop(sprintf("%d of 1600 records missing; first missing: %s",length(missing),missing[1]))
methods <- c("cancor","ginv",paste0("ridge_",c(.0001,.001,.01,.1,1)))
tab <- lapply(seq_along(infiles),function(k) {
 z <- read.csv(infiles[k],stringsAsFactors=FALSE)
 expect <- if (ps[k]<400L) methods else methods[-1]
 stopifnot(identical(z$method,expect),all(z$p==ps[k]),all(z$replication==reps[k]),
           all(z$seed==2009150200L+reps[k]),all(is.finite(z$CR)),
           max(abs(12*z$CR-round(12*z$CR)))<1e-10,all(z$CR>=0 & z$CR<=1))
 z$hits <- round(12*z$CR)
 z
})
z <- do.call(rbind,tab)
a <- aggregate(hits~method+p,z,sum)
a$n <- 200L
a$CR_percent <- 100*a$hits/(12*a$n)
a <- a[order(match(a$method,methods),match(a$p,p)),c("method","p","n","CR_percent")]
if(length(args)==2L) {
 stopifnot(!file.exists(args[[2]]))
 write.csv(a,args[[2]],row.names=FALSE)
} else print(a,row.names=FALSE)
