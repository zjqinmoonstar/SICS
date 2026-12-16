#!/usr/bin/env Rscript
# Rscript simulation/table3/run.R CONFIGURATION OUT [REPS]
# CONFIGURATION is 31..57; REPS defaults to 1..200, or give comma-separated IDs.
argv <- commandArgs(TRUE)
stopifnot(length(argv) %in% 2:3)
cfg <- as.integer(argv[[1L]])
reps <- if (length(argv) == 3L) as.integer(strsplit(argv[[3L]], ",", fixed = TRUE)[[1L]]) else 1:200
stopifnot(cfg %in% 31:57, length(reps) > 0L, all(reps %in% 1:200), !anyDuplicated(reps))
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))
Sys.setenv(R06_ROOT = dirname(script))
source(file.path(dirname(script), "experiment44.R"))
out <- argv[[2L]]
if (!dir.exists(out)) stopifnot(dir.create(out, recursive = TRUE))
for (raw in reps) {
  task <- cfg - 30L + (raw - 1L) * 27L
  stopifnot(!file.exists(file.path(out, sprintf("task%05d.rds", task))))
  q <- one44(task, FALSE)
  commit44(q, out)
  if (!all(vapply(q$methods, function(m) isTRUE(m$ok), logical(1)))) stop("A recorded fit failed: ", task)
}
