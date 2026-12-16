table2_design <- function(configuration, rep) {
  stopifnot(configuration %in% 1:30, rep %in% 1:200)
  i <- configuration - 1L
  T <- c(400L, 500L, 600L)[i %/% 10L + 1L]
  jp <- c(.3, .4, .5, .6, .7)[(i %% 10L) %/% 2L + 1L]
  m0 <- i %% 2L + 2L
  modified <- configuration %in% c(1:4, 11:14)
  seed <- as.integer((if (modified) 1600000000 else 1900000000) + configuration * 10000 + rep)
  tx_seed <- as.integer((if (modified) 1400000000 else 2100000000) + configuration * 10000 + rep)
  list(configuration = configuration, T = T, jp = jp, m0 = m0, rep = rep,
       modified = modified, seed = seed, tx_seed = tx_seed)
}
table2_data <- function(job) {
  T <- job$T
  pz <- floor((job$jp + 1) * T^.45) + 1L
  oldpw <- max(8L, floor(job$jp * T^.45))
  pw <- if (job$modified) max(oldpw, floor(5 * log(T)) + 1L - pz) else oldpw
  m <- job$m0
  prefix <- if (job$modified) "m15f43_domain_v1_cfg" else "m15f43_cfg"
  config <- codex_config(id = paste0(prefix, job$configuration),
    T = T, pz = pz, pw = pw, rF = floor(log(T)),
    breaks = floor(seq_len(m) * T / (m + 1L)) + 1L)
  dat <- codex_generate(config, job$seed)
  dat$base_data_sha <- digest::digest(dat, algo = "sha256")
  j <- floor(2 * pz / 5) + 1L
  seg <- findInterval(seq_len(T), dat$breaks) + 1L
  before <- rep(c(-.5, 1), length.out = m + 1L)[seg]
  after <- rep(c(.5, 1), length.out = m + 1L)[seg]
  stopifnot(identical(as.numeric(dat$truth[, j]), before))
  dat$y <- dat$y + dat$X[, j] * (after - before)
  dat$truth[, j] <- after
  if (job$modified) dat$dimension_design <- list(name = "minimum_strict_R06_domain_v1",
    original_pw = oldpw, new_pw = pw, original_p = pz + oldpw, new_p = pz + pw)
  dat
}
