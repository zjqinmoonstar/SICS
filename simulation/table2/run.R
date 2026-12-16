#!/usr/bin/env Rscript
# Rscript simulation/table2/run.R CONFIGURATION REP TX_SOURCE_DIRECTORY OUTPUT_DIRECTORY
# Each fresh draw is used by both methods; no stored result is read.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
cfg <- as.integer(args[[1L]])
rep <- as.integer(args[[2L]])
tx_sources <- normalizePath(args[[3L]], mustWork = TRUE)
tx_files <- c("eBIC.R", "gBIC.R", "cluster_point.R", "epison_screening.R", "agl.R", "BA.R")
missing <- tx_files[!file.exists(file.path(tx_sources, tx_files))]
if (length(missing)) stop("Cannot read external TX source file(s): ", paste(missing, collapse = ", "),
                          ". On Windows use a folder with an ASCII path.")
out <- args[[4L]]
if (!dir.exists(out)) dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(out))
dst <- file.path(out, sprintf("cfg%02d_rep%03d.csv", cfg, rep))
stopifnot(!file.exists(dst))
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))
dir <- dirname(script)
root <- dirname(dirname(dir))
source(file.path(root, "R", "scheme_A.R"), keep.source = FALSE)
source(file.path(dir, "design.R"))
source(file.path(dir, "tx_adapter.R"))
library(MASS)
library(gglasso)
job <- table2_design(cfg, rep)
dat <- table2_data(job)
ours <- tryCatch({
  a <- fit_A(dat)
  list(PCE = as.integer(length(a$fit$breaks) == length(dat$breaks)), error = "")
}, error = function(e) list(PCE = 0L, error = conditionMessage(e)))
tx <- tryCatch({
  a <- tx_pce_fit(dat, job$tx_seed, tx_sources)
  list(PCE = a$PCE, error = "")
}, error = function(e) list(PCE = 0L, error = conditionMessage(e)))
row <- as.data.frame(job[c("configuration", "T", "jp", "m0", "rep")])
row$ours_PCE <- ours$PCE
row$tx_PCE <- tx$PCE
row$ours_error <- ours$error
row$tx_error <- tx$error
tmp <- paste0(dst, ".", Sys.getpid(), ".tmp")
write.csv(row, tmp, row.names = FALSE)
stopifnot(file.rename(tmp, dst))
if (nzchar(tx$error)) stop(tx$error)
