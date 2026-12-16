args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
base <- normalizePath(args[1],mustWork=TRUE)
which_design <- as.integer(args[2]); which_rep <- as.integer(args[3])
library(jsonlite); library(digest)
doc <- fromJSON(file.path(base,'reported_designs.json'),simplifyVector=FALSE)
design <- doc$designs[[which_design]]
stopifnot(identical(design$design,which_design), which_rep %in% seq_len(design$replications))
seed <- if(!is.null(design$seed_first)) design$seed_first + which_rep - 1L else design$seeds[[which_rep]]
source(file.path(base,'joint_core.R')); source(file.path(base,'dgp_candidate.R')); source(file.path(base,'metrics_c9.R'))
dat <- generate16(doc$designs[[which_design]]$config, seed)
a <- fit_A(dat)
print(metrics_c9(dat,a))
