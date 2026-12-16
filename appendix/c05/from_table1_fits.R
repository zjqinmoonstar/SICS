#!/usr/bin/env Rscript
# Rscript appendix/c05/from_table1_fits.R TABLE1_OUT OUTPUT_CSV
# Generate TABLE1_OUT with simulation/table1/run.R --save-fits.
# This reproduces the support/path columns, including FPCE. Runtime and peak
# memory require the separate single-process benchmark on the target host.
argv <- commandArgs(TRUE)
stopifnot(length(argv) == 2L, !file.exists(argv[[2L]]))
files <- sort(list.files(file.path(argv[[1L]], "fits"), pattern = "^run_[0-9]{5}\\.rds$", full.names = TRUE))
stopifnot(length(files) > 0L)
compute <- function(f) {
  dat <- f$data
  fit <- f$result$fit
  T <- length(dat$y)
  actual <- c(1L, dat$breaks, T + 1L)
  estimated <- c(1L, fit$breaks, T + 1L)
  true_support <- lapply(actual[-length(actual)], function(i) which(dat$truth[i, ] != 0))
  estimated_support <- lapply(fit$regimes, function(regime) regime$selected)
  truth_union <- unique(unlist(true_support))
  estimate_union <- unique(unlist(estimated_support))
  FP <- FDP <- ESR <- 0
  for (i in seq_along(estimated_support)) {
    g <- estimated_support[[i]]
    for (j in seq_along(true_support)) {
      overlap <- max(0, min(estimated[i+1L], actual[j+1L]) - max(estimated[i], actual[j]))
      false <- length(setdiff(g, true_support[[j]]))
      FP <- FP + overlap * false / T
      FDP <- FDP + overlap * false / max(1, length(g)) / T
      ESR <- ESR + overlap * setequal(g, true_support[[j]]) / T
    }
  }
  c(FPCE = 100 * (length(f$result$before) == length(dat$breaks)),
    PCE = 100 * (length(fit$breaks) == length(dat$breaks)),
    SSP = 100 * all(truth_union %in% estimate_union),
    MSS = length(estimate_union), FP = FP, FDP = 100 * FDP, ESR = 100 * ESR,
    path_mse = f$criteria$path_mse)
}
rows <- do.call(rbind, lapply(files, function(p) compute(readRDS(p))))
se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
point <- colMeans(rows)
errors <- apply(rows, 2L, se)
point[["URMSE"]] <- sqrt(point[["path_mse"]])
errors[["URMSE"]] <- if (point[["URMSE"]] > 0) errors[["path_mse"]] / (2 * point[["URMSE"]]) else NA_real_
records <- list.files(file.path(argv[[1L]], "records"), pattern = "^run_[0-9]{5}\\.json$")
stopifnot(length(records) >= nrow(rows))
output <- data.frame(metric = names(point), value = point, MCSE = errors, returned = nrow(rows), attempted = length(records))
# In the formal run all 200 fits returned; do not silently change the denominator.
if (nrow(rows) != length(records)) stop("Missing fitted draws, cannot reproduce the formal table's denominators")
write.csv(output[output$metric != "path_mse", ], argv[[2L]], row.names = FALSE)
