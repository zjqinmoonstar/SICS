# Table 3 uses the 27 no-break designs numbered 31--57 in the original job plan.
design44 <- function(cfg) {
  stopifnot(cfg %in% 31:57)
  j <- cfg - 31L
  list(T = c(400L, 500L, 600L)[j %/% 9L + 1L],
       jp = (j %% 9L) %/% 3L + 2L,
       b0 = c(0.2, 0.3, 0.4)[j %% 3L + 1L])
}
data_study <- function(cfg, raw, validation = FALSE) {
  row <- design44(cfg)
  T <- row$T
  jp <- row$jp
  pz <- floor((jp + 1) * T^.45) + 1L
  rF <- floor((jp + 3) * log(T)) + 1L
  conf <- codex_config(id = paste0("section4.4_cfg", cfg),
                       T = T, pz = pz, pw = pz, rF = rF, breaks = integer())
  seed <- as.integer(if (validation) 1800000000 + cfg * 10000 + raw else 1700000000 + cfg * 100000 + raw)
  dat <- codex_generate(conf, seed)
  noise <- dat$y - rowSums(dat$X * dat$truth)
  beta <- numeric(2L * pz)
  beta[pz + seq_len(8)] <- .75 * row$b0
  dat$truth <- matrix(beta, T, length(beta), byrow = TRUE)
  dat$y <- drop(dat$X %*% beta) + noise
  dat$support <- pz + seq_len(8)
  dat$section <- 4.4
  dat$study_configuration <- cfg
  dat
}
# Ten consecutive folds for the SLasso benchmark, as in the original comparison.
foldid_vec <- function(TT, k) {
  stopifnot(TT >= k, k >= 1L)
  ceiling(seq_len(TT) / (TT / k))
}
