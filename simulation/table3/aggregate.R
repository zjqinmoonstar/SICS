#!/usr/bin/env Rscript
# Rscript simulation/table3/aggregate.R RECORD_DIRECTORY OUTPUT_CSV
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, !file.exists(args[[2L]]))
files <- sort(list.files(args[[1L]], pattern = "^task[0-9]{5}\\.json$", full.names = TRUE))
stopifnot(length(files) > 0L)
records <- lapply(files, jsonlite::read_json)
task <- vapply(records, function(r) r$task, numeric(1))
stopifnot(!anyDuplicated(task))
groups <- split(records, vapply(records, function(r) r$configuration, numeric(1)))
rows <- lapply(groups, function(g) {
  j <- g[[1L]]
  do.call(rbind, lapply(c(Ours = "Ours_R06", MS = "MS_Slasso_intercept"), function(key) {
    fits <- lapply(g, function(r) r$methods[[key]])
    stopifnot(all(vapply(fits, function(f) isTRUE(f$ok), logical(1))))
    data.frame(T = j$T, jp = j$jp, b0 = j$b0, method = key, n = length(g),
               RMSE = sqrt(mean(vapply(fits, function(f) f$metric$SSE, numeric(1)))),
               SCR = mean(vapply(fits, function(f) 100 * f$metric$recall, numeric(1))))
  }))
})
write.csv(do.call(rbind, rows), args[[2L]], row.names = FALSE)
