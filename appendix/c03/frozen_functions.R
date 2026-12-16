# Data generation and screening shared by the reported C.3–C.4 designs.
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
  u <- cfg$error_scale*u
  kappa <- runif(pz,.4,.6)
  z <- matrix(0,T,pz); previous <- rep(0,pz)
  for (t in seq_len(T)) { previous <- kappa*previous+ez[t,]; z[t,] <- previous }
  q1 <- q2 <- numeric(pw); q1[c(1,3,5,7)] <- .5; q2[c(2,4,6,8)] <- .5
  orthogonal <- qr.Q(qr(cbind(q1,q2,matrix(rnorm(pw*(pw-2)),pw,pw-2))))
  orthogonal[,1] <- q1; orthogonal[,2] <- q2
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
    beta[pz+seq_len(8),regime] <- coint_amp
  }
  if (cfg$scenario == "sign_reversal") {
    # Keep other active coordinates nonzero in the pooled regression.
    beta[active_z[1],] <- rep(c(1,-1),length.out=ncol(beta))
  }
  if (cfg$scenario == "short_regime") {
    beta[active_z[1],] <- 0
    beta[active_z[1], min(2,ncol(beta))] <- 1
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
  y <- cfg$y_scale*(signal+u+mean_path)
  true_path <- cfg$y_scale*true_path
  codex_assert(max(abs(crossprod(Q,beta[pz+seq_len(pw),,drop=FALSE]))) < 1e-7,
               "DGP failed cointegration constraint")
  list(y=y,X=X,truth=true_path,breaks=cfg$breaks,
       support=which(colSums(abs(true_path))>0),Q=Q,
       intercept=cfg$y_scale*mean_path,configuration=cfg,seed=seed)
}

codex_sics <- function(y,X,d,tolerance=1e-10) {
  X <- as.matrix(X); T <- nrow(X); p <- ncol(X)
  codex_assert(d>=1 && d<=p,"Invalid selected dimension")
  codex_assert(p<T,"Unregularized SICS requires p<T")
  yc <- y-mean(y); tss <- sum(yc^2)
  codex_assert(tss>0 && all(is.finite(X)),"Invalid screening sample")
  xc <- sweep(X,2,colMeans(X),"-"); scales <- sqrt(colSums(xc^2))
  codex_assert(all(scales>.Machine$double.eps),"SICS constant column")
  xs <- sweep(xc,2,scales,"/"); decomposition <- svd(xs,nu=p,nv=p)
  codex_assert(min(decomposition$d)>tolerance*max(decomposition$d),"SICS rank/conditioning failure")
  b <- drop(decomposition$v %*% (crossprod(decomposition$u,yc)/decomposition$d))
  inv_diagonal <- rowSums(sweep(decomposition$v,2,decomposition$d,"/")^2)
  rss <- sum((yc-drop(xs %*% b))^2)
  deletion <- b^2/inv_diagonal
  cc <- 1-(rss+deletion)/tss
  list(selected=sort(order(-deletion,seq_len(p))[seq_len(d)]),cc=cc,
       deletion=deletion/tss,condition=max(decomposition$d)/min(decomposition$d),rank=p)
}
