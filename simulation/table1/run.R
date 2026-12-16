#!/usr/bin/env Rscript
# Generate the formal Table 1 simulations with their original seed plan.
# Rscript simulation/table1/run.R CELL OUT [REPS] [--save-fits], defaults to the full 200-draw cell.
# Cells 1..27: T = 400,500,600, with jp = 2,3,4 and DGP = 1,2,3 nested in that order.
argv <- commandArgs(TRUE)
keep_fits <- "--save-fits" %in% argv
argv <- argv[argv != "--save-fits"]
stopifnot(length(argv) %in% 2:3)
cell <- as.integer(argv[[1L]])
reps <- if (length(argv) == 3L) as.integer(strsplit(argv[[3L]], ",", fixed = TRUE)[[1L]]) else 1:200
stopifnot(cell %in% 1:27, length(reps) > 0L, all(reps %in% 1:200), !anyDuplicated(reps))
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))
root <- dirname(dirname(dirname(script)))
ids <- paste((cell - 1L) * 200L + reps, collapse = ",")
args <- c("--vanilla", shQuote(file.path(root, "main.R")), "--table1-ids", ids, "--out", shQuote(argv[[2L]]), if (keep_fits) "--save-fits")
quit(status = system2(file.path(R.home("bin"), "Rscript"), args))
