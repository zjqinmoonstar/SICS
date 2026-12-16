# Usage: Rscript appendix/c01/formal/run.R P REPLICATION OUT_DIR [ARCHIVED_INPUT_RDS]
# The optional archive input is for auditing an already recorded design draw.
args <- commandArgs(TRUE)
if(length(args) < 3L || length(args) > 4L || !all(grepl("^[0-9]+$",args[1:2]))) {
  stop("Usage: Rscript run.R P REPLICATION OUT_DIR [ARCHIVED_INPUT_RDS]")
}
p <- as.integer(args[[1]]); i <- as.integer(args[[2]])
below <- c(160L,380L,390L,398L); above <- c(402L,410L,450L,500L)
stopifnot(p %in% c(below,above), i %in% 1:200)
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),value=TRUE))
base <- dirname(normalizePath(entry,winslash="/",mustWork=TRUE))
out <- args[[3]]; dir.create(out,showWarnings=FALSE,recursive=TRUE)
dest <- file.path(out,sprintf("p%d_%03d.csv",p,i))
stopifnot(!file.exists(dest))
Sys.setenv(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
env <- new.env()
seed <- 2009150200L+i
if (p %in% below) {
  sys.source(file.path(base,"dgp_below_T.R"),envir=env)
  sys.source(file.path(base,"fit_below_T.R"),envir=env)
  generate <- env$new_dgp1_data
  fit <- env$new_dgp1_fit
} else {
  data_file <- if (p %in% c(402L,410L)) "dgp_p402_p410.R" else paste0("dgp_p",p,".R")
  sys.source(file.path(base,data_file),envir=env)
  sys.source(file.path(base,"fit_above_T.R"),envir=env)
  env$spec <- list(lambda=c(.0001,.001,.01,.1,1),tolerance=sqrt(.Machine$double.eps))
  generate <- env$new_above_data
  fit <- env$fit
}
if (length(args)==4L) {
  a <- readRDS(args[[4]])
  if(!requireNamespace("digest",quietly=TRUE)) stop("digest is required for archived input validation")
  stopifnot(identical(a$sha256,digest::digest(a$payload,algo="sha256")))
  dat <- a$payload
} else dat <- generate(seed,p)
stopifnot(dat$seed==seed,all(dim(dat$X)==c(400L,p)),
          dat$configuration$d==24L,dat$configuration$rF==30L)
a <- fit(dat)
stopifnot(!is.null(names(a$CR)),all(is.finite(a$CR)),all(a$CR %in% ((0:12)/12)))
tab <- data.frame(p=p,replication=i,seed=seed,method=names(a$CR),CR=unname(a$CR))
tmp <- tempfile(pattern=".c01_",tmpdir=out)
write.csv(tab,tmp,row.names=FALSE)
stopifnot(!file.exists(dest),file.rename(tmp,dest))
cat(sprintf("C.1 p=%d replication=%d: %s\n",p,i,normalizePath(dest,winslash="/")))
