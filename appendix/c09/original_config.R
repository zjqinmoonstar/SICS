# Definitions only. M13-PREP-R06-1. No data generation at source time.
m13_config <- function() list(
  study_id='M13-T15-20261026-R01', protocol='SICS-CV-R06-v1.0',
  status='FROZEN_FOR_AUTHORIZED_RUN', T=600L, pz=40L, pw=20L, rF=4L,
  replications=200L, seed_base=1616200000L, seed_stride=100000L,
  scenarios=c('baseline','variance_break','conditional_het','outliers',
              'volatility_episode','distribution_change','misspecified'),
  m=c(0L,1L), branches=c('raw','split','normalized'),
  active=c(5L,15L,25L,35L,41L,42L),
  A=c(.80,.60,.60,.80,.75,-.75), B=c(.50,.95,.95,.50,1.05,-1.05),
  rho_z=.3, rho_e=.2, variance_sd=1.25, het_base=.8, het_weight=.2,
  outlier_probability=.005, outlier_magnitude=3, episode_sd=1.35,
  episode_fraction=c(.70,.80), predictor_scale=1.2, nonlinear=.15, nuisance_fraction=1/3,
  coverage_fraction=.05, a2=c(1.75,1.80,1.85,1.90,1.95,2.00,2.05,2.10,2.15,2.20,2.25,2.30),
  rng=c('Mersenne-Twister','Inversion','Rejection'),
  anchor_diagnostic=TRUE, replacement=FALSE, robust_branch=FALSE)

m13_seed <- function(k,r,cfg=m13_config()) {
  stopifnot(k %in% seq_along(cfg$T), r %in% seq_len(cfg$replications))
  as.integer(cfg$seed_base+cfg$seed_stride*k+r)
}

m13_key <- function(T,scenario,m,r) sprintf('T%d_%s_m%d_r%03d',T,scenario,m,r)
