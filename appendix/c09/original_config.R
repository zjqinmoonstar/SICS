m13_config <- function() list(
  study_id='C9', T=600L, pz=40L, pw=20L, rF=4L,
  replications=200L, seed_base=1616200000L, seed_stride=100000L,
  scenarios=c('baseline','variance_break','conditional_het','outliers',
              'volatility_episode','distribution_change','misspecified'),
  m=1L,
  active=c(5L,15L,25L,35L,41L,42L),
  A=c(.80,.60,.60,.80,.75,-.75), B=c(.50,.95,.95,.50,1.05,-1.05),
  rho_z=.3, rho_e=.2, variance_sd=1.20, het_base=.84, het_weight=.16,
  outlier_probability=.005, outlier_magnitude=2.4, episode_sd=1.28,
  episode_fraction=c(.70,.80), predictor_scale=1.16, nonlinear=.12, nuisance_fraction=1/3,
  rng=c('Mersenne-Twister','Inversion','Rejection'))

m13_seed <- function(k,r,cfg=m13_config()) {
  stopifnot(k %in% seq_along(cfg$T), r %in% seq_len(cfg$replications))
  as.integer(cfg$seed_base+cfg$seed_stride*k+r)
}
