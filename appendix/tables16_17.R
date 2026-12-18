args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
table_id <- as.integer(args[1])
design <- as.integer(args[2])
rep_id <- as.integer(args[3])
stopifnot(table_id %in% c(16L,17L),rep_id %in% 1:200,
          design %in% seq_len(if(table_id==16L) 7L else 14L))
dir.create(args[4],recursive=TRUE,showWarnings=FALSE)
out <- file.path(args[4],sprintf("table%d_%02d_%03d.csv",table_id,design,rep_id))
stopifnot(!file.exists(out))
base <- file.path("appendix","c10")
source("R/scheme_A.R")
source(file.path(base,"metrics_c9.R"))
if(table_id==16L){
  source("appendix/c09/original_config.R")
  source("appendix/c09/original_dgp.R")
  cfg <- m13_config()
  cfg$replications <- 600L
  dat <- m13_generate(1L,cfg$scenarios[design],1L,400L+rep_id,cfg)
} else {
  library(digest)
  source(file.path(base,"dgp_candidate.R"))
  doc <- jsonlite::fromJSON(file.path(base,"reported_designs.json"),simplifyVector=FALSE)
  spec <- doc$designs[[design]]
  dat <- generate16(spec$config,spec$seed_first+199L+rep_id)
}
select_ch <- function(centers,scores,h,Ch,n){
  radius <- (as.integer(round(10*Ch))*h)%/%10L
  available <- rep(TRUE,length(centers))
  for(b in c(1L,n+1L)) available[centers>=b-radius & centers<b+radius] <- FALSE
  chosen <- integer()
  limit <- if(n==600L) floor(.5*log(n)^1.5) else min(10L,floor(log(n)^1.5))
  for(k in seq_len(limit)){
    ix <- which(available)
    if(!length(ix)) break
    b <- centers[ix[which.max(scores[ix])]]
    chosen <- c(chosen,b)
    available[centers>=b-radius & centers<b+radius] <- FALSE
  }
  chosen
}
fit <- fit_A(dat,nested_sizes=FALSE)
z <- metrics_c9(dat,fit)
row <- data.frame(table_id=table_id,design=design,replication=rep_id,seed=dat$seed,
                  CR=z$CR,PCE=z$PCE,HD100=z$HD100_nonempty,SSE=z$regime_SSE_correct,
                  mhat=z$mhat,ah=fit$hcv$ah,Ch=fit$hcv$Ch,a1=fit$hcv$a1)
write.csv(row,out,row.names=FALSE)
