# Usage: Rscript confirm.R OUTPUT_DIRECTORY RHO_INDEX [REPLICATIONS]
args <- commandArgs(TRUE)
stopifnot(length(args)%in%c(2L,3L))
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1L]),winslash="/"))
source(file.path(here,"frozen_functions.R"))
out <- args[1L]; worker <- as.integer(args[2L])
n <- if(length(args)==3L)as.integer(args[3L]) else 200L
stopifnot(worker%in%1:4,is.finite(n),1L<=n,n<=200L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rho <- c(0,.5,.9,.95)[worker]; d <- 18L
for(kind in c("Background","Surrogate")) {
  cfg <- codex_config(T=500L,pz=40L,pw=40L,rF=6L,d=d,
    scenario=if(kind=="Surrogate")"surrogate" else "baseline",
    rho=if(kind=="Background")rho else 0,surrogate_rho=if(kind=="Surrogate")rho else 0)
  rows <- lapply(seq_len(n),function(r) {
    dat <- codex_generate(cfg,2026190000L+r)
    points <- c(1L,cfg$breaks,cfg$T+1L)
    expected <- c(1,.5,1)[findInterval(1:cfg$T,points)]
    stopifnot(identical(dat$truth[,9],expected),length(dat$support)==12)
    cc <- vapply(seq_len(80L),function(i)stats::cancor(dat$X[,-i,drop=FALSE],matrix(dat$y,ncol=1))$cor[1]^2,numeric(1))
    selected <- sort(order(cc,seq_len(80L))[seq_len(d)])
    audit <- codex_sics(dat$y,dat$X,d); err <- max(abs(cc-audit$cc))
    stopifnot(err<1e-9,identical(selected,audit$selected))
    data.frame(design=kind,rho=rho,replication=r,seed=dat$seed,d=d,target=as.integer(9L%in%selected))
  })
  dest <- file.path(out,sprintf("%s_%d.csv",kind,worker))
  stopifnot(!file.exists(dest))
  write.csv(do.call(rbind,rows),dest,row.names=FALSE)
}
