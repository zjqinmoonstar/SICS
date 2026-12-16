# C.6 input generator, restricted to the 800-run historical T=600 experiment.
# The formal 7 November joint-estimator archive consumed these data from the
# 26 October Major10 R06 generator's same-sign, corr=.50 configuration.
# Preserve its RNG order and archived configuration metadata for reproducibility.
c06_generate <- function(rep, rho) {
  stopifnot(length(rep)==1L, rep %in% 1:200,
            length(rho)==1L, rho %in% c(0,.3,.6,.9))
  seed <- 2101040000L + as.integer(rep)
  T <- 600L; pz <- 20L; pw <- 20L; rF <- 6L
  breaks <- c(201L,401L)
  cfg <- list(id="baseline", T=T, pz=pz, pw=pw, rF=rF,
              breaks=breaks, scenario="baseline",
              d=floor(2*log(T))+1L, h=floor(10*T^0.2), M=ceiling(2*log(T)),
              Ch=1.25, rank_tol=1e-10, ratio_tol=1e-10, ratio_first=2L,
              delta=0L, penalty="paper_rss", omega1=1, omega2=1.5,
              signal_scale=1, jump_scale=1, rho=.50, surrogate_rho=0,
              endogeneity=rho, y_scale=1, error_scale=1,
              version="codex_review_protocol_v1",
              coefficient_design="round04_same_sign_corr050")
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(seed)
  correlated <- function(p) {
    covariance <- .50^abs(outer(seq_len(p),seq_len(p),"-"))
    matrix(rnorm(T*p),T,p) %*% chol(covariance)
  }
  ez <- sqrt(2)*correlated(pz)
  e <- sqrt(2)*correlated(pw)
  v <- sqrt(2)*matrix(rnorm(T*rF),T,rF)
  epsilon <- sqrt(2)*rnorm(T)
  kappa <- runif(pz,.4,.6)
  z <- matrix(0,T,pz); previous <- numeric(pz)
  for (t in seq_len(T)) {
    previous <- kappa*previous+ez[t,]
    z[t,] <- previous
  }
  q1 <- q2 <- numeric(pw)
  q1[c(1,3,5,7)] <- .5; q2[c(2,4,6,8)] <- .5
  basis <- qr.Q(qr(cbind(q1,q2,matrix(rnorm(pw*(pw-2L)),pw,pw-2L))))
  Q <- basis[,seq.int(pw-rF+1L,pw),drop=FALSE]
  X <- cbind(z,apply(v,2,cumsum)%*%t(Q)+e)
  active_z <- c(5L,9L,13L,17L)
  beta <- matrix(0,pz+pw,3L)
  beta[active_z,] <- cbind(c(1,.5,.5,1),c(.5,1,1,.5),c(1,.5,.5,1))
  beta[pz+seq_len(8),] <- matrix(c(.75,1.5,.75),8L,3L,byrow=TRUE)
  truth <- matrix(0,T,pz+pw); signal <- numeric(T)
  starts <- c(1L,breaks); ends <- c(breaks-1L,T)
  for (regime in seq_along(starts)) {
    ii <- seq.int(starts[regime],ends[regime])
    truth[ii,] <- matrix(beta[,regime],length(ii),pz+pw,byrow=TRUE)
    signal[ii] <- drop(X[ii,,drop=FALSE]%*%truth[ii[1],])
  }
  u <- rho*v[,1]+sqrt(1-rho^2)*epsilon
  list(y=signal+u,X=X,truth=truth,breaks=breaks,
       support=which(colSums(abs(truth))>0),Q=Q,intercept=numeric(T),
       configuration=cfg,seed=seed)
}
