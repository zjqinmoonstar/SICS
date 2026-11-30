# New code written by Codex for Reviewer 1.
# All reusable R functions for the new review experiments belong in this file.
# No archived numerical script is overwritten or sourced by these algorithms.
# Indices: breaks are the first observations of new regimes; [s,l) is half-open.
# A new, explicitly documented protocol; NOT a claim of legacy-result replication.

codex_assert <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}

codex_config <- function(id = "baseline", T = 400L, pz = 20L, pw = 20L,
                         rF = 6L, breaks = NULL, scenario = "baseline", ...) {
  if (is.null(breaks)) breaks <- floor(c(1/3, 2/3) * T) + 1L
  configuration <- list(id=id, T=as.integer(T), pz=as.integer(pz), pw=as.integer(pw),
    rF=as.integer(rF), breaks=as.integer(breaks), scenario=scenario,
    d=min(pz+pw, floor(2*log(T))+1L), h=floor(10*T^0.2),
    M=ceiling(2*log(T)), Ch=1.25, rank_tol=1e-10, ratio_tol=1e-10,
    ratio_first=2L, delta=0L, penalty="paper_rss", omega1=1,
    omega2=1.5, signal_scale=1, jump_scale=1, rho=0, surrogate_rho=0, endogeneity=0,
    y_scale=1, error_scale=1, version="codex_review_protocol_v1")
  modifyList(configuration, list(...))
}

codex_gaussian_correlated <- function(T, p, rho = 0) {
  covariance <- rho^abs(outer(seq_len(p),seq_len(p),"-"))
  matrix(rnorm(T*p),T,p) %*% chol(covariance)
}

codex_generate <- function(configuration, seed) {
  cfg <- configuration
  RNGkind(kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  set.seed(as.integer(seed))
  T <- cfg$T; pz <- cfg$pz; pw <- cfg$pw; p <- pz+pw; rF <- cfg$rF
  codex_assert(pz >= 8 && pw >= 8 && rF > 0 && rF <= pw-2, "Invalid DGP dimensions")
  points <- c(1L, sort(cfg$breaks), T+1L)
  codex_assert(all(diff(points)>1), "True regimes must contain at least two observations")
  # Innovations have variance 2; AR coefficients are fixed over time within a draw.
  ez <- sqrt(2)*codex_gaussian_correlated(T,pz,cfg$rho)
  e <- sqrt(2)*codex_gaussian_correlated(T,pw,cfg$rho)
  v <- sqrt(2)*matrix(rnorm(T*rF),T,rF)
  u <- sqrt(2)*rnorm(T)
  if (cfg$endogeneity != 0) {
    rho <- cfg$endogeneity
    codex_assert(abs(rho)<1, "Innovation correlation must be less than one")
    u <- rho*v[,1]+sqrt(1-rho^2)*u
  }
  if (cfg$scenario == "heavy_tail") u <- sqrt(2/3)*rt(T,df=3)
  if (cfg$scenario == "heteroskedastic") u <- u*sqrt(0.25+0.75*(ez[,1]^2/2))
  if (cfg$scenario == "variance_break") u[seq.int(floor(T/2)+1,T)] <- 3*u[seq.int(floor(T/2)+1,T)]
  if (cfg$scenario == "volatility_episode") {
    at <- seq.int(floor(.45*T),floor(.55*T)); u[at] <- 4*u[at]
  }
  if (cfg$scenario == "outliers") {
    at <- sample.int(T,max(1L,floor(.01*T))); u[at] <- u[at]+12*sqrt(2)*sample(c(-1,1),length(at),replace=TRUE)
  }
  u <- cfg$error_scale*u
  kappa <- runif(pz,.4,.6)
  z <- matrix(0,T,pz); previous <- rep(0,pz)
  for (t in seq_len(T)) { previous <- kappa*previous+ez[t,]; z[t,] <- previous }
  if (cfg$scenario == "distribution_change") z[seq.int(floor(T/2)+1,T),] <- 3*z[seq.int(floor(T/2)+1,T),]
  q1 <- q2 <- numeric(pw); q1[c(1,3,5,7)] <- .5; q2[c(2,4,6,8)] <- .5
  if (cfg$scenario == "dense_cointegration") {
    orthogonal <- qr.Q(qr(matrix(rnorm(pw*pw),pw,pw)))
  } else {
    orthogonal <- qr.Q(qr(cbind(q1,q2,matrix(rnorm(pw*(pw-2)),pw,pw-2))))
    # QR sign conventions do not alter null spaces. Fix the prescribed first vectors.
    orthogonal[,1] <- q1; orthogonal[,2] <- q2
  }
  Q <- orthogonal[,seq.int(pw-rF+1,pw),drop=FALSE]
  factors <- apply(v,2,cumsum)
  if (rF==1) factors <- matrix(factors,T,1)
  w <- factors %*% t(Q)+e
  X <- cbind(z,w)
  active_z <- floor(seq_len(4)*pz/5)+1L
  beta <- matrix(0,p,length(points)-1L)
  b_odd <- c(1,-.5,.5,1); b_even <- c(.5,1,1,.5)
  for (regime in seq_len(ncol(beta))) {
    even <- regime %% 2 == 0
    beta[active_z,regime] <- b_odd + as.numeric(even)*cfg$jump_scale*(b_even-b_odd)
    coint_amp <- .75+as.numeric(even)*cfg$jump_scale*.75
    if (cfg$scenario == "dense_cointegration") {
      beta[pz+seq_len(pw),regime] <- (2*coint_amp)*(orthogonal[,1]+orthogonal[,2])
    } else beta[pz+seq_len(8),regime] <- coint_amp
  }
  if (cfg$scenario == "sign_reversal") {
    # Keep other active coordinates nonzero in the pooled regression.
    beta[active_z[1],] <- rep(c(1,-1),length.out=ncol(beta))
  }
  if (cfg$scenario == "target_constant") beta[active_z[1],] <- 1
  if (cfg$scenario == "short_regime") {
    beta[active_z[1],] <- 0
    beta[active_z[1], min(2,ncol(beta))] <- 1
  }
  if (cfg$scenario == "support_change" && ncol(beta)>=2L) {
    beta[active_z[1],seq(2,ncol(beta),by=2)] <- 0
    beta[1,seq(2,ncol(beta),by=2)] <- 1
  }
  if (cfg$scenario == "surrogate") {
    # Coordinate 1 is inactive; approximate reconstruction of active_z[1].
    rho <- cfg$surrogate_rho
    codex_assert(abs(rho)<1,"Surrogate correlation must be less than one")
    X[,1] <- rho*X[,active_z[1]]+sqrt(1-rho^2)*sqrt(var(X[,active_z[1]]))*rnorm(T)
  }
  beta <- cfg$signal_scale*beta
  true_path <- matrix(0,T,p); signal <- numeric(T)
  for (regime in seq_len(ncol(beta))) {
    at <- seq.int(points[regime],points[regime+1]-1L)
    true_path[at,] <- matrix(beta[,regime],length(at),p,byrow=TRUE)
    signal[at] <- drop(X[at,,drop=FALSE] %*% beta[,regime])
  }
  mean_path <- numeric(T)
  if (cfg$scenario == "mean_shift") mean_path[seq.int(floor(T/2)+1,T)] <- 3
  if (cfg$scenario == "misspecified") signal <- signal+.5*(X[,active_z[1]]^2-mean(X[,active_z[1]]^2))
  y <- cfg$y_scale*(signal+u+mean_path)
  true_path <- cfg$y_scale*true_path
  codex_assert(max(abs(crossprod(Q,beta[pz+seq_len(pw),,drop=FALSE]))) < 1e-7,
               "DGP failed cointegration constraint")
  list(y=y,X=X,truth=true_path,breaks=cfg$breaks,
       support=which(colSums(abs(true_path))>0),Q=Q,
       intercept=cfg$y_scale*mean_path,configuration=cfg,seed=seed)
}

