# Run in a scratch folder. Supply the path to this section and a new CSV.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(2L,3L,4L))
base <- normalizePath(args[1], mustWork=TRUE)
dest <- args[2]; stopifnot(!file.exists(dest))
library(jsonlite); library(digest)
doc <- fromJSON(file.path(base,'reported_designs.json'),simplifyVector=FALSE)
source(file.path(base,'joint_core.R')); source(file.path(base,'dgp_candidate.R')); source(file.path(base,'metrics_c9.R'))
designs <- if(length(args)>=3L) as.integer(args[3]) else seq_along(doc$designs)
for(d in designs) {
 j <- doc$designs[[d]]
 reps <- if(length(args)==4L) as.integer(args[4]) else seq_len(j$replications)
 for(r in reps) {
  stopifnot(r %in% seq_len(j$replications))
  seed <- if(!is.null(j$seed_first)) j$seed_first+r-1L else j$seeds[[r]]
  dat <- generate16(j$config, seed)
  m <- metrics_c9(dat,fit_A(dat))
  row <- data.frame(design=d,seed=seed,case=j$case,round=j$round,rep=r,ok=TRUE,CR=m$CR,PCE=m$PCE,HD=m$HD100_nonempty,SSE=m$regime_SSE_correct,zero=m$zero_break)
  fresh <- !file.exists(dest)
  write.table(row, dest, sep=',', row.names=FALSE, col.names=fresh, quote=FALSE, append=!fresh)
 }
}
