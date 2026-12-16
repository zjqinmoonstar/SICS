#!/usr/bin/env Rscript
# Rscript simulation/table2/aggregate.R RECORD_DIRECTORY_OR_COMBINED_CSV OUTPUT_CSV
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, !file.exists(args[[2L]]))
if (dir.exists(args[[1L]])) {
  files <- sort(list.files(args[[1L]], "^cfg[0-9]{2}_rep[0-9]{3}\\.csv$", full.names = TRUE))
  stopifnot(length(files) > 0L)
  data <- do.call(rbind, lapply(files, read.csv))
} else {
  data <- read.csv(args[[1L]])
}
stopifnot(!anyDuplicated(data[c("configuration", "rep")]),
          all(data$ours_PCE %in% 0:1), all(data$tx_PCE %in% 0:1),
          all(is.na(data$tx_error) | !nzchar(data$tx_error)))
rows <- lapply(split(data, data$configuration), function(g) {
  n <- nrow(g)
  z <- g[1L, c("configuration", "T", "jp", "m0")]
  z$attempted <- n
  for (key in c("ours_PCE", "tx_PCE")) {
    z[[key]] <- 100 * mean(g[[key]])
    z[[paste0(key, "_MCSE")]] <- 100 * sqrt(mean(g[[key]]) * (1 - mean(g[[key]])) / n)
  }
  z
})
write.csv(do.call(rbind, rows), args[[2L]], row.names = FALSE)
