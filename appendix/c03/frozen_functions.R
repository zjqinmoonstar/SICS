# ISOLATED DEVELOPMENT COPY: not the module loaded by active simulations.
# Base SHA: 1dc33d9395645e1c9bb03f0628bfeb2e32042c01b715f2c8477155316bad88af
# Original functions retained; new TX functions appended below. No formal runs.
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

codex_ols <- function(y, X, tolerance=1e-10, positive_df=TRUE) {
  X <- as.matrix(X); n <- length(y); p <- ncol(X)
  if (nrow(X)!=n || !all(is.finite(y)) || !all(is.finite(X))) return(list(ok=FALSE,reason="nonfinite_or_shape"))
  if (n <= p+as.integer(positive_df)) return(list(ok=FALSE,reason="insufficient_df"))
  yc <- y-mean(y)
  if (p==0L) return(list(ok=TRUE,beta=numeric(),intercept=mean(y),rss=sum(yc^2),rank=0L,rcond=1))
  xc <- sweep(X,2,colMeans(X),"-"); scales <- sqrt(colSums(xc^2))
  if (any(scales<=.Machine$double.eps)) return(list(ok=FALSE,reason="constant_column"))
  xs <- sweep(xc,2,scales,"/")
  qrfit <- qr(xs,tol=tolerance,LAPACK=FALSE)
  if (qrfit$rank<p) return(list(ok=FALSE,reason="rank_deficient"))
  rc <- rcond(qr.R(qrfit))
  if (!is.finite(rc) || rc<tolerance) return(list(ok=FALSE,reason="ill_conditioned",rcond=rc))
  b <- drop(qr.coef(qrfit,yc))/scales
  residual <- yc-drop(xc %*% b)
  list(ok=TRUE,beta=b,intercept=mean(y)-sum(colMeans(X)*b),rss=sum(residual^2),rank=p,rcond=rc)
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

codex_block_sics <- function(y,X,d,tolerance=1e-10) {
  T <- nrow(X); width <- max(ncol(X)+3L,floor(T/2))
  codex_assert(width<T,"Insufficient observations for block screening")
  starts <- unique(c(seq.int(1,T-width+1L,by=max(1L,floor(width/2))),T-width+1L))
  score <- rep(-Inf,ncol(X))
  for (start in starts) {
    at <- seq.int(start,start+width-1L)
    current <- codex_sics(y[at],X[at,,drop=FALSE],d,tolerance)
    score <- pmax(score,current$deletion)
  }
  list(selected=sort(order(-score,seq_along(score))[seq_len(d)]),score=score,width=width)
}

codex_segment_fit <- function(y,X,breaks,tolerance=1e-10) {
  points <- c(1L,sort(unique(as.integer(breaks))),length(y)+1L)
  if (any(diff(points)<=ncol(X)+1L)) return(list(ok=FALSE,reason="segment_df",rss=Inf))
  rss <- 0; fits <- vector("list",length(points)-1L)
  for (i in seq_along(fits)) {
    at <- seq.int(points[i],points[i+1]-1L)
    fit <- codex_ols(y[at],X[at,,drop=FALSE],tolerance)
    if (!fit$ok) return(list(ok=FALSE,reason=fit$reason,rss=Inf))
    rss <- rss+fit$rss; fits[[i]] <- fit
  }
  list(ok=TRUE,rss=rss,fits=fits,points=points)
}

codex_rcrs <- function(y,X,cfg,ratio=TRUE,contrast="raw") {
  T <- length(y); h <- as.integer(cfg$h); p <- ncol(X)
  codex_assert(2*h>p+1,"Local OLS infeasible")
  landscape <- rep(NA_real_,T)
  for (l in seq.int(h+1L,T+1L-h)) {
    at <- seq.int(l-h,l+h-1L)
    fit <- codex_ols(y[at],X[at,,drop=FALSE],cfg$rank_tol)
    if (!fit$ok) next
    value <- fit$rss
    if (contrast != "raw") {
      left <- seq.int(l-h,l-1L); right <- seq.int(l,l+h-1L)
      f1 <- codex_ols(y[left],X[left,,drop=FALSE],cfg$rank_tol)
      f2 <- codex_ols(y[right],X[right,,drop=FALSE],cfg$rank_tol)
      if (!f1$ok || !f2$ok) next
      value <- max(0,fit$rss-f1$rss-f2$rss)
      if (contrast=="normalized_split") value <- value/max(f1$rss+f2$rss,.Machine$double.eps)
    }
    landscape[l] <- value
  }
  current <- codex_segment_fit(y,X,integer(),cfg$rank_tol)
  codex_assert(current$ok,"Initial OLS infeasible")
  order_found <- integer(); rss <- current$rss
  working <- landscape; working[!is.finite(working)] <- -Inf
  # Endpoint and spacing feasibility are checked before accepting each candidate.
  for (iteration in seq_len(cfg$M)) {
    possible <- which(is.finite(working))
    if (!length(possible)) break
    possible <- possible[order(-working[possible],possible)]
    accepted <- FALSE
    for (l in possible) {
      radius <- ceiling(cfg$Ch*h)
      if (any(abs(l-c(1L,T+1L,order_found))<radius)) {working[l]<- -Inf;next}
      global <- codex_segment_fit(y,X,c(order_found,l),cfg$rank_tol)
      if (!global$ok) {working[l]<- -Inf;next}
      order_found <- c(order_found,l); rss <- c(rss,global$rss)
      working[abs(seq_len(T)-l)<radius] <- -Inf
      accepted <- TRUE; break
    }
    if (!accepted) break
  }
  K <- length(order_found); ratios <- rep(NA_real_,K)
  if (K>=max(2L,cfg$ratio_first)) {
    gains <- pmax(0,-diff(rss))
    for (k in seq.int(max(2L,cfg$ratio_first),K)) {
      if (gains[k-1L]>cfg$ratio_tol*max(rss[1],.Machine$double.eps)) ratios[k]<-gains[k]/gains[k-1L]
    }
  }
  finite <- which(is.finite(ratios))
  keep <- if (ratio && length(finite)) min(K,finite[which.min(ratios[finite])]-1L+cfg$delta) else K
  # If fewer than 2 usable gains exist, retain all feasible candidates for IC.
  list(breaks=sort(head(order_found,keep)),order=order_found,rss=rss,ratios=ratios,
       landscape=landscape,ratio_fallback=!length(finite))
}

codex_ic_breaks <- function(y,X,breaks,penalty,tolerance=1e-10) {
  retained <- sort(breaks); current <- codex_segment_fit(y,X,retained,tolerance)$rss+length(retained)*penalty
  path <- list(c(length(retained),current))
  while (length(retained)) {
    candidates <- vapply(seq_along(retained),function(j) codex_segment_fit(y,X,retained[-j],tolerance)$rss+(length(retained)-1)*penalty,numeric(1))
    j <- which.min(candidates)
    if (!length(j) || !is.finite(candidates[j]) || candidates[j]>current) break
    retained <- retained[-j]; current <- candidates[j]; path[[length(path)+1L]]<-c(length(retained),current)
  }
  list(breaks=retained,path=path)
}

codex_ic_predictors <- function(y,X,selected,penalty,tolerance=1e-10) {
  retained <- sort(selected)
  current <- codex_ols(y,X[,retained,drop=FALSE],tolerance)
  codex_assert(current$ok,"Regime predictor OLS infeasible")
  ic <- current$rss+length(retained)*penalty
  while(length(retained)) {
    candidates <- vapply(seq_along(retained),function(j) {
      fit <- codex_ols(y,X[,retained[-j],drop=FALSE],tolerance)
      if (fit$ok) fit$rss+(length(retained)-1)*penalty else Inf
    },numeric(1))
    j <- which.min(candidates)
    if (!length(j)||!is.finite(candidates[j])||candidates[j]>ic) break
    retained <- retained[-j]; ic <- candidates[j]
  }
  fit <- codex_ols(y,X[,retained,drop=FALSE],tolerance)
  list(selected=retained,fit=fit)
}

codex_refine <- function(y,X,breaks,tolerance=1e-10,max_sweeps=3L) {
  retained <- sort(breaks)
  if (!length(retained)) return(retained)
  min_n <- ncol(X)+2L
  for (sweep in seq_len(max_sweeps)) {
    old <- retained
    for (j in seq_along(retained)) {
      left <- if(j==1L) 1L else retained[j-1L]
      right <- if(j==length(retained)) length(y)+1L else retained[j+1L]
      if(right-left<2*min_n) next
      options <- seq.int(left+min_n,right-min_n)
      values <- vapply(options,function(l) {
        a <- seq.int(left,l-1L); b <- seq.int(l,right-1L)
        f1<-codex_ols(y[a],X[a,,drop=FALSE],tolerance);f2<-codex_ols(y[b],X[b,,drop=FALSE],tolerance)
        if(f1$ok&&f2$ok)f1$rss+f2$rss else Inf
      },numeric(1))
      if(any(is.finite(values)))retained[j]<-options[which.min(values)]
    }
    if(identical(old,retained))break
  }
  retained
}

codex_pipeline <- function(data,variant="sics",cfg=data$configuration) {
  if(variant=="slasso")return(codex_slasso(data))
  codex_assert(variant %in% c("sics","all","oracle","block_sics","split","normalized_split",
    "no_ratio","no_break_elimination","no_predictor_elimination","local_refine","sics_bp","all_bp"),"Unknown estimator")
  y<-data$y;X<-data$X;T<-length(y);p<-ncol(X)
  selected <- if(variant%in%c("all","all_bp"))seq_len(p) else if(variant=="oracle")data$support else
    if(variant=="block_sics")codex_block_sics(y,X,cfg$d,cfg$rank_tol)$selected else
      codex_sics(y,X,cfg$d,cfg$rank_tol)$selected
  contrast<-if(variant=="split")"split" else if(variant=="normalized_split")"normalized_split" else "raw"
  rcrs<-if(variant%in%c("sics_bp","all_bp"))codex_bai_perron(y,X[,selected,drop=FALSE],cfg) else
    codex_rcrs(y,X[,selected,drop=FALSE],cfg,ratio=variant!="no_ratio",contrast=contrast)
  prefit<-codex_segment_fit(y,X[,selected,drop=FALSE],rcrs$breaks,cfg$rank_tol)
  df<-T-(length(selected)+1L)*(length(rcrs$breaks)+1L)
  codex_assert(prefit$ok&&df>0,"Preliminary variance fit infeasible")
  variance<-prefit$rss/df
  unit<-if(cfg$penalty=="variance_rss")variance else 1
  penalty1<-cfg$omega1*sqrt(T)*unit
  breaks<-if(variant%in%c("no_break_elimination","sics_bp","all_bp"))rcrs$breaks else codex_ic_breaks(y,X[,selected,drop=FALSE],rcrs$breaks,penalty1,cfg$rank_tol)$breaks
  if(variant=="local_refine")breaks<-codex_refine(y,X[,selected,drop=FALSE],breaks,cfg$rank_tol)
  points<-c(1L,breaks,T+1L);path<-matrix(0,T,p);intercepts<-numeric(T);sets<-vector("list",length(points)-1L)
  for(i in seq_along(sets)) {
    at<-seq.int(points[i],points[i+1]-1L)
    penalty2<-cfg$omega2*sqrt(length(at))*unit
    out<-if(variant=="no_predictor_elimination")list(selected=selected,fit=codex_ols(y[at],X[at,selected,drop=FALSE],cfg$rank_tol)) else
      codex_ic_predictors(y[at],X[at,,drop=FALSE],selected,penalty2,cfg$rank_tol)
    codex_assert(out$fit$ok,"Final fit failed")
    if(length(out$selected))path[at,out$selected]<-matrix(out$fit$beta,length(at),length(out$selected),byrow=TRUE)
    intercepts[at]<-out$fit$intercept;sets[[i]]<-out$selected
  }
  list(selected=selected,breaks=breaks,path=path,intercepts=intercepts,sets=sets,rcrs=rcrs)
}

codex_metrics <- function(data,estimate) {
  truth<-data$support;chosen<-estimate$selected;T<-length(data$y)
  fp<-length(setdiff(chosen,truth));tp<-length(intersect(chosen,truth))
  exact_path<-mean(rowSums((abs(estimate$path)>0)!=(abs(data$truth)>0))==0)
  missing_break<-if(length(data$breaks))if(length(estimate$breaks))max(vapply(data$breaks,function(x)min(abs(x-estimate$breaks)),numeric(1))) else T else 0
  extra_break<-if(length(estimate$breaks))if(length(data$breaks))max(vapply(estimate$breaks,function(x)min(abs(x-data$breaks)),numeric(1))) else T else 0
  list(ssp=as.numeric(all(truth%in%chosen)),recall=tp/max(1,length(truth)),selected_size=length(chosen),
    true_support_size=length(truth),
    fp=fp,fdp=fp/max(1,length(chosen)),exact_screen=as.numeric(setequal(truth,chosen)),
    true_m=length(data$breaks),estimated_m=length(estimate$breaks),
    correct_m=as.numeric(length(data$breaks)==length(estimate$breaks)),
    hd=max(missing_break,extra_break),break_neighborhood_cover=as.numeric(missing_break<=data$configuration$h),
    coefficient_path_mse=mean(rowSums((estimate$path-data$truth)^2)),
    support_path_exact=exact_path,final_mean_size=mean(rowSums(abs(estimate$path)>0)),
    final_fdp=mean(rowSums((abs(estimate$path)>0)&(data$truth==0))/pmax(1,rowSums(abs(estimate$path)>0))))
}

# Historical elementary functions retained explicitly for equivalence tests.
# These intentionally do not center or add intercepts, unlike codex_ols above.
codex_legacy_reg_beta <- function(Xd,Yd) solve(t(Xd)%*%Xd)%*%t(Xd)%*%Yd
codex_legacy_reg_sigma <- function(Xd,Yd,times) (1/times)*(t(Yd)%*%Yd-t(Yd)%*%Xd%*%codex_legacy_reg_beta(Xd,Yd))
codex_legacy_BIC <- function(sigma,Q,num_samples,lambda_b=1) num_samples*sigma+Q*lambda_b*sqrt(num_samples)
codex_legacy_breve_S <- function(S,num_samples,h_T) {
  Shat<-c()
  for(t in c(S,num_samples))Shat<-union(Shat,seq(t-ceiling(1.25*h_T),t+floor(1.25*h_T),1))
  Shat[Shat>0&Shat<=num_samples]
}

# Experiment registry: drivers contain no function definitions and select one ID.
# This registry is a NEW numerical protocol, not an alteration of old tables.
codex_case <- function(configuration, variants=c("sics"), task="pipeline") {
  list(configuration=configuration,variants=variants,task=task)
}

codex_cases <- function(comment) {
  base <- codex_config()
  cases <- list()
  add <- function(id, changes=list(), variants="sics", task="pipeline") {
    configuration <- modifyList(base,c(list(id=id),changes))
    cases[[length(cases)+1L]] <<- codex_case(configuration,variants,task)
  }
  if(comment=="Major02") {
    for(T in c(200L,400L,800L)) for(fraction in c(.1,.2,.3)) {
      half_p<-as.integer(T*fraction/2)
      add(sprintf("T%d_p%d",T,2*half_p),list(T=T,pz=half_p,pw=half_p,rF=4L,
        breaks=floor(c(1/3,2/3)*T)+1L,d=12L),c("sics","naive_screen"),"screen")
    }
    return(cases)
  }
  if(comment=="Major04") {
    add("baseline",variants=c("sics","block_sics"),task="screen")
    add("equal_sign_reversal",list(scenario="sign_reversal",breaks=201L),c("sics","block_sics"),"screen")
    add("equal_constant_control",list(scenario="target_constant",breaks=201L),c("sics","block_sics"),"screen")
    for(width in c(40L,80L,120L)) add(paste0("short_",width),
      list(scenario="short_regime",breaks=c(201L-width%/%2L,201L+width%/%2L)),c("sics","block_sics"),"screen")
    for(width in c(40L,80L,120L)) add(paste0("short_",width,"_constant_control"),
      list(scenario="target_constant",breaks=c(201L-width%/%2L,201L+width%/%2L)),c("sics","block_sics"),"screen")
  } else if(comment=="Major06") {
    for(rho in c(0,.5,.9,.99)) {
      add(paste0("correlated_",rho),list(rho=rho),task="screen")
      add(paste0("surrogate_",rho),list(scenario="surrogate",surrogate_rho=rho),task="screen")
    }
  } else if(comment=="Major07") {
    # Assess downstream break/path behavior as well as the screening bottleneck.
    add("sparse")
    add("dense_d12",list(scenario="dense_cointegration"))
    add("dense_d24",list(scenario="dense_cointegration",d=24L))
    add("dense_d32",list(scenario="dense_cointegration",d=32L))
  } else if(comment=="Major10") {
    for(rho in c(0,.3,.6,.9)) add(paste0("innovation_rho_",rho),list(endogeneity=rho))
  } else if(comment=="Major13") {
    for(scenario in c("baseline","variance_break","heteroskedastic","outliers",
                       "volatility_episode","distribution_change","misspecified")) {
      add(paste0(scenario,"_no_slope_break"),list(scenario=scenario,breaks=integer()),c("sics","split","normalized_split"))
      add(paste0(scenario,"_two_slope_breaks"),list(scenario=scenario),c("sics","split","normalized_split"))
    }
  } else if(comment=="Major14") {
    for(T in c(400L,600L,800L)) add(paste0("T",T),list(T=T,breaks=floor(c(1/3,2/3)*T)+1L,
      h=floor(10*T^.2),d=floor(2*log(T))+1L,M=ceiling(2*log(T))),c("sics","local_refine"))
  } else if(comment=="Major15") {
    for(scale in c(.1,1,10)) for(penalty in c("paper_rss","variance_rss"))
      add(paste0(penalty,"_scale_",scale),list(y_scale=scale,penalty=penalty))
    for(d in c(12L,16L,20L))add(paste0("d_",d),list(d=d,penalty="variance_rss"))
    for(h in c(25L,33L,45L))add(paste0("h_",h),list(h=h,penalty="variance_rss"))
    for(Ch in c(1,1.25,1.5))add(paste0("Ch_",Ch),list(Ch=Ch,penalty="variance_rss"))
    for(M in c(6L,12L,18L))add(paste0("M_",M),list(M=M,penalty="variance_rss"))
    for(mult in c(.5,1,2)) {
      add(paste0("omega1_",mult),list(omega1=mult,penalty="variance_rss"))
      add(paste0("omega2_",mult),list(omega2=1.5*mult,penalty="variance_rss"))
    }
  } else if(comment=="Major16") {
    add("no_break",list(breaks=integer()))
    for(T in c(400L,600L,800L,1200L)) {
      m<-max(1L,floor(T^.4)-8L)
      add(paste0("increasing_T",T,"_m",m),list(T=T,breaks=floor(seq_len(m)*T/(m+1))+1L,
        h=floor(10*T^.2),d=floor(2*log(T))+1L,M=ceiling(2*log(T))))
    }
    for(scenario in c("support_change","heavy_tail","heteroskedastic","dense_cointegration"))
      add(scenario,list(scenario=scenario))
    add("weak_coefficients",list(signal_scale=.3))
    add("weak_breaks",list(jump_scale=.2))
    add("irregular_breaks",list(breaks=c(81L,181L,321L)))
    add("close_breaks",list(breaks=c(181L,211L)))
    add("correlated_nonspherical",list(rho=.8))
  } else if(comment=="Major17") {
    # Partial competitor registry: TX and fused penalties remain explicitly pending.
    for(p in c(20L,40L))add(paste0("feasible_p",p),list(pz=p%/%2L,pw=p%/%2L,rF=4L),
      c("sics","sics_bp","all_bp"))
    for(rF in c(2L,6L,12L))add(paste0("no_break_mixed_rF",rF),list(breaks=integer(),rF=rF),c("sics","slasso"))
  } else if(comment=="Major18") {
    for(scenario in c("baseline","support_change"))add(scenario,list(scenario=scenario),
      c("all","oracle","sics","no_predictor_elimination","no_ratio","no_break_elimination"))
  } else if(comment=="Major19") {
    for(T in c(400L,600L,800L))add(paste0("T",T),list(T=T,breaks=floor(c(1/3,2/3)*T)+1L,
      h=floor(10*T^.2),d=floor(2*log(T))+1L,M=ceiling(2*log(T))))
  } else stop(paste("No verified experiment registry for",comment),call.=FALSE)
  cases
}

codex_naive_screen <- function(y,X,d,tolerance=1e-10) {
  p<-ncol(X);tss<-sum((y-mean(y))^2)
  cc<-vapply(seq_len(p),function(i) {
    fit<-codex_ols(y,X[,-i,drop=FALSE],tolerance)
    codex_assert(fit$ok,"Leave-one-out OLS failed")
    1-fit$rss/tss
  },numeric(1))
  list(selected=sort(order(cc,seq_len(p))[seq_len(d)]),cc=cc)
}

codex_screen_metrics <- function(data,selected) {
  truth<-data$support;tp<-length(intersect(truth,selected));fp<-length(setdiff(selected,truth))
  target<-floor(data$configuration$pz/5)+1L
  list(ssp=as.numeric(all(truth%in%selected)),recall=tp/max(1,length(truth)),
    selected_size=length(selected),fp=fp,fdp=fp/max(1,length(selected)),
    exact_screen=as.numeric(setequal(truth,selected)),target_included=as.numeric(target%in%selected),
    true_support_size=length(truth))
}

codex_time_utc <- function() format(Sys.time(),"%Y-%m-%dT%H:%M:%OS3Z",tz="UTC")

# One immutable envelope per result. A truncated file is never counted as complete.
codex_write_record <- function(path,payload) {
  codex_assert(!file.exists(path),paste("Refusing to overwrite",path))
  dir.create(dirname(path),showWarnings=FALSE,recursive=TRUE)
  temporary<-paste0(path,".partial_",Sys.getpid())
  envelope<-list(payload=payload,sha256=digest::digest(payload,algo="sha256"))
  saveRDS(envelope,temporary,compress=FALSE)
  verified<-readRDS(temporary)
  codex_assert(identical(envelope,verified),"Checkpoint readback failed")
  codex_assert(file.rename(temporary,path),"Checkpoint rename failed")
  invisible(path)
}

codex_read_record <- function(path) {
  envelope<-readRDS(path)
  codex_assert(is.list(envelope)&&identical(envelope$sha256,
    digest::digest(envelope$payload,algo="sha256")),paste("Corrupt checkpoint",path))
  envelope$payload
}

codex_seed_plan <- function(phase,replications,seed_base=NULL) {
  bases<-c(test=530000L,smoke=630000L,pilot=730000L,tuning=1730000L,
    validation=2730000L,final=3730000L,benchmark=4730000L)
  codex_assert(length(phase)==1L&&phase%in%names(bases),"Unregistered phase; use test/smoke/pilot/tuning/validation/final/benchmark")
  codex_assert(length(replications)==1L&&is.finite(replications)&&replications==as.integer(replications)&&
    replications>0L&&replications<100000L,"Replications must be an integer from 1 to 99999")
  lower<-unname(bases[phase])
  if(is.null(seed_base))seed_base<-lower
  codex_assert(length(seed_base)==1L&&is.finite(seed_base)&&seed_base==as.integer(seed_base)&&
    seed_base>=lower&&seed_base+replications<=lower+99999L,
    "Seed override/replication range leaves the allocated phase interval")
  list(phase=phase,seed_base=as.integer(seed_base),first=as.integer(seed_base+1L),
    last=as.integer(seed_base+replications),allocated=c(lower+1L,lower+99999L))
}

codex_validate_record <- function(record,signature,comment,case_id,replication,seed,variant) {
  expected<-list(signature=signature,comment=comment,case_id=case_id,
    replication=as.integer(replication),seed=as.integer(seed),variant=variant)
  codex_assert(all(vapply(names(expected),function(key)identical(record[[key]],expected[[key]]),logical(1))),
    "Checkpoint identity does not match its manifest/filename/seed")
  codex_assert(record$status%in%c("complete","failed"),"Unknown checkpoint status")
  codex_assert(length(record$data_sha256)==1L&&grepl("^[0-9a-f]{64}$",record$data_sha256),"Invalid paired-data hash")
  invisible(TRUE)
}

codex_run_case <- function(case,comment,replications,phase,module_path,result_root,seed_base=NULL) {
  codex_assert(requireNamespace("digest",quietly=TRUE),"Package digest is required")
  seed_plan<-codex_seed_plan(phase,replications,seed_base);seed_base<-seed_plan$seed_base
  signature_input<-list(comment=comment,case=case,phase=phase,seed_base=seed_base,
    seed_rule="seed_base + replication; nonoverlapping phase intervals; common random numbers across cases/variants",
    algorithm_seed_rule="100000000 + data seed, reset before each method to remove method-order dependence",
    RNG=c(kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection"),record_schema=2L,
    module_sha256=digest::digest(file=module_path,algo="sha256"),R=R.version.string,
    packages=lapply(c("digest","glmnet","strucchange"),function(package)
      list(name=package,version=if(requireNamespace(package,quietly=TRUE))as.character(packageVersion(package)) else "absent")))
  signature<-digest::digest(signature_input,algo="sha256")
  directory<-file.path(result_root,comment,paste0(phase,"_",case$configuration$id,"_",substr(signature,1,16)))
  dir.create(directory,showWarnings=FALSE,recursive=TRUE)
  manifest_path<-file.path(directory,"manifest.rds")
  if(!file.exists(manifest_path))codex_write_record(manifest_path,list(signature=signature,
    specification=signature_input,created_utc=codex_time_utc(),session=capture.output(sessionInfo())))
  else codex_assert(identical(codex_read_record(manifest_path)$signature,signature),"Manifest mismatch")
  counts<-c(computed=0L,resumed=0L,failed=0L)
  for(replication in seq_len(replications)) {
    seed<-as.integer(seed_base+replication)
    paths<-file.path(directory,sprintf("rep_%06d_%s.rds",replication,case$variants))
    if(all(file.exists(paths))) {
      old<-lapply(paths,codex_read_record)
      for(v in seq_along(old))codex_validate_record(old[[v]],signature,comment,case$configuration$id,
        replication,seed,case$variants[v])
      codex_assert(length(unique(vapply(old,function(x)x$data_sha256,character(1))))==1L,
        "Completed method checkpoints refer to different generated samples")
      counts["resumed"]<-counts["resumed"]+length(old)
      counts["failed"]<-counts["failed"]+sum(vapply(old,function(x)x$status!="complete",logical(1)))
      next
    }
    data<-codex_generate(case$configuration,seed)
    data_hash<-digest::digest(list(y=data$y,X=data$X,truth=data$truth),algo="sha256")
    for(v in seq_along(case$variants)) {
      path<-paths[v];variant<-case$variants[v]
      if(file.exists(path)) {
        old<-codex_read_record(path)
        codex_validate_record(old,signature,comment,case$configuration$id,replication,seed,variant)
        codex_assert(identical(old$data_sha256,data_hash),"Paired data checksum changed")
        counts["resumed"]<-counts["resumed"]+1L
        counts["failed"]<-counts["failed"]+as.integer(old$status!="complete")
        next
      }
      algorithm_seed<-as.integer(100000000L+seed)
      set.seed(algorithm_seed)
      started<-codex_time_utc();gc(reset=TRUE);timing<-proc.time()
      answer<-tryCatch({
        if(case$task=="screen") {
          fit<-switch(variant,sics=codex_sics(data$y,data$X,case$configuration$d),
            block_sics=codex_block_sics(data$y,data$X,case$configuration$d),
            naive_screen=codex_naive_screen(data$y,data$X,case$configuration$d),stop("Unknown screen"))
          list(status="complete",metrics=codex_screen_metrics(data,fit$selected),estimate=fit)
        } else {
          fit<-codex_pipeline(data,variant)
          # Do not store full T x p paths: seed/config/hash regenerate them exactly.
          list(status="complete",metrics=codex_metrics(data,fit),
            estimate=list(selected=fit$selected,breaks=fit$breaks,sets=fit$sets,
              order=fit$rcrs$order,rss=fit$rcrs$rss,ratios=fit$rcrs$ratios,
              ratio_fallback=fit$rcrs$ratio_fallback))
        }
      },error=function(e)list(status="failed",error=conditionMessage(e),metrics=list()))
      elapsed<-proc.time()-timing
      memory<-gc()
      record<-c(list(signature=signature,comment=comment,case_id=case$configuration$id,
        replication=replication,seed=seed,algorithm_seed=algorithm_seed,variant=variant,data_sha256=data_hash,
        started_utc=started,finished_utc=codex_time_utc(),elapsed_seconds=unname(elapsed["elapsed"]),
        cpu_seconds=unname(sum(elapsed[c("user.self","sys.self")])),
        R_heap_max_used_MB=sum(memory[,6]),
        memory_note="Sum of R gc maximum Ncell and Vcell usage; NOT process peak working set"),answer)
      codex_write_record(path,record)
      counts["computed"]<-counts["computed"]+1L
      counts["failed"]<-counts["failed"]+as.integer(answer$status!="complete")
    }
    if(replication%%10L==0L||replication==replications) {
      cat(comment,case$configuration$id,replication,"/",replications,
        "complete or explicit failure; failures:",counts["failed"],"\n");flush.console()
    }
  }
  list(directory=directory,signature=signature,counts=counts)
}

codex_binomial_interval <- function(successes,n,level=.95) {
  codex_assert(n>=1&&successes>=0&&successes<=n,"Invalid binomial count")
  z<-qnorm((1+level)/2);p<-successes/n;denominator<-1+z^2/n
  centre<-(p+z^2/(2*n))/denominator
  half<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/denominator
  c(lower=max(0,centre-half),upper=min(1,centre+half))
}

codex_summarize_directory <- function(directory) {
  files<-list.files(directory,pattern="^rep_[0-9]+_.*[.]rds$",full.names=TRUE)
  records<-lapply(files,codex_read_record)
  summaries<-list()
  for(variant in unique(vapply(records,function(x)x$variant,character(1)))) {
    group<-Filter(function(x)x$variant==variant,records)
    successful<-Filter(function(x)x$status=="complete",group)
    metric_names<-unique(unlist(lapply(successful,function(x)names(x$metrics))))
    metric_names<-unique(c(metric_names,"elapsed_seconds","R_heap_max_used_MB"))
    for(metric in metric_names) {
      values<-if(metric%in%c("elapsed_seconds","R_heap_max_used_MB"))vapply(group,function(x)x[[metric]],numeric(1)) else
        vapply(successful,function(x)if(is.null(x$metrics[[metric]]))NA_real_ else x$metrics[[metric]],numeric(1))
      probability<-metric%in%c("ssp","exact_screen","target_included","correct_m","break_neighborhood_cover")
      # A computational failure does not achieve a success event. Errors remain explicit.
      if(probability)values<-c(values,rep(0,length(group)-length(successful)))
      values<-values[is.finite(values)];n<-length(values)
      value<-if(n)mean(values) else NA_real_
      se<-if(probability&&n)sqrt(value*(1-value)/n) else if(n>1)sd(values)/sqrt(n) else NA_real_
      interval<-if(probability&&n)codex_binomial_interval(sum(values),n) else c(lower=NA_real_,upper=NA_real_)
      summaries[[length(summaries)+1L]]<-list(variant=variant,metric=metric,mean=value,mcse=se,
        lower95=unname(interval[1]),upper95=unname(interval[2]),
        interval_method=if(probability)"Wilson binomial, 95%" else "not computed",
        n=n,attempted=length(group),failed=length(group)-length(successful),
        denominator=if(probability)"all attempted replications; failed computation counts as non-success" else
          "all finite values; coefficient error is NOT conditioned on correct break count")
      if(metric=="coefficient_path_mse") {
        rmse<-sqrt(value)
        summaries[[length(summaries)+1L]]<-list(variant=variant,metric="coefficient_path_rmse",
          mean=rmse,mcse=if(is.finite(rmse)&&rmse>0)se/(2*rmse) else if(is.finite(rmse)&&rmse==0)0 else NA_real_,
          n=n,attempted=length(group),failed=length(group)-length(successful),
          aggregation="sqrt of mean replication MSE; MCSE by delta method, not mean replication RMSE",
          denominator="all finite returned paths, irrespective of estimated break count; failures reported separately")
      }
    }
  }
  list(directory=directory,created_utc=codex_time_utc(),source_hashes=lapply(files,function(path)
    list(file=basename(path),sha256=digest::digest(file=path,algo="sha256"))),summaries=summaries)
}

codex_cli <- function(args,default_replications=500L) {
  options<-list(replications=default_replications,phase="pilot",run=FALSE,case=NULL,seed_base=NULL)
  for(arg in args) {
    if(arg=="--run")options$run<-TRUE
    else if(grepl("^--replications=",arg))options$replications<-as.integer(sub("^--replications=","",arg))
    else if(grepl("^--phase=",arg))options$phase<-sub("^--phase=","",arg)
    else if(grepl("^--case=",arg))options$case<-sub("^--case=","",arg)
    else if(grepl("^--seed-base=",arg))options$seed_base<-as.numeric(sub("^--seed-base=","",arg))
    else stop(paste("Unknown argument",arg),call.=FALSE)
  }
  options$seed_plan<-codex_seed_plan(options$phase,options$replications,options$seed_base)
  options$seed_base<-options$seed_plan$seed_base
  options
}

codex_review_main <- function(comment,script_directory,args=commandArgs(trailingOnly=TRUE)) {
  options<-codex_cli(args,if(comment=="Major02")20L else 500L)
  cases<-codex_cases(comment)
  if(!is.null(options$case))cases<-Filter(function(x)x$configuration$id==options$case,cases)
  codex_assert(length(cases)>0,"No matching case")
  cat("NEW review protocol:",comment,"; cases:",length(cases),"; replications:",options$replications,"\n")
  cat("Phase:",options$phase,"; data seeds:",options$seed_plan$first,"through",options$seed_plan$last,"\n")
  if(!options$run) {
    for(case in cases)cat(case$configuration$id,":",paste(case$variants,collapse=", "),"\n")
    cat("Plan only. Add --run to execute. Final/validation seeds are disjoint from pilot/tuning seeds.\n")
    return(invisible(cases))
  }
  result_root<-file.path(script_directory,"results")
  loaded_hash<-digest::digest(file=file.path(script_directory,"new_sics_functions.R"),algo="sha256")
  plan_path<-file.path(result_root,"run_plans",paste0(comment,"_",options$phase,"_",
    format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid(),".rds"))
  codex_write_record(plan_path,list(created_utc=codex_time_utc(),comment=comment,
    phase=options$phase,replications_per_case=options$replications,seed_plan=options$seed_plan,
    expected_method_records=options$replications*sum(vapply(cases,function(x)length(x$variants),integer(1))),
    cases=cases,module_sha256=loaded_hash,R=R.version.string,platform=R.version$platform,
    logical_cores=parallel::detectCores(),status="planned; completion requires every expected result record"))
  cat("Saved immutable run plan:",plan_path,"\n")
  for(case in cases) {
    codex_assert(identical(loaded_hash,digest::digest(file=file.path(script_directory,"new_sics_functions.R"),algo="sha256")),
      "Module changed during execution; stop and restart using a frozen code version")
    result<-codex_run_case(case,comment,options$replications,options$phase,
      file.path(script_directory,"new_sics_functions.R"),result_root,options$seed_base)
    summary<-codex_summarize_directory(result$directory)
    summary_path<-file.path(result$directory,paste0("summary_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid(),".rds"))
    codex_write_record(summary_path,summary)
    print(result$counts)
  }
  invisible(TRUE)
}

codex_unit_tests <- function(script_directory) {
  phases<-c("test","smoke","pilot","tuning","validation","final","benchmark")
  intervals<-lapply(phases,codex_seed_plan,replications=1000L)
  stopifnot(length(unique(vapply(intervals,function(x)x$seed_base,integer(1))))==length(phases))
  for(i in seq_along(intervals))for(j in seq_along(intervals))if(i<j)
    stopifnot(intervals[[i]]$allocated[2]<intervals[[j]]$allocated[1] ||
      intervals[[j]]$allocated[2]<intervals[[i]]$allocated[1])
  stopifnot(codex_cli(c("--phase=final","--replications=1000"))$seed_base==3730000L,
    inherits(try(codex_seed_plan("final",1000L,730000L),silent=TRUE),"try-error"),
    inherits(try(codex_seed_plan("final",100000L),silent=TRUE),"try-error"),
    inherits(try(codex_seed_plan("unregistered",1L),silent=TRUE),"try-error"))
  zero_interval<-codex_binomial_interval(0,1000);one_interval<-codex_binomial_interval(1000,1000)
  stopifnot(zero_interval[1]<1e-15,zero_interval[2]>0,
    one_interval[1]<1,abs(one_interval[2]-1)<1e-15,
    max(abs(zero_interval-(1-rev(one_interval))))<1e-14)
  set.seed(971L)
  X<-matrix(rnorm(300*20),300,20);y<-1+X[,1]-2*X[,5]+rnorm(300)
  fast<-codex_sics(y,X,8);slow<-codex_naive_screen(y,X,8)
  stopifnot(identical(fast$selected,slow$selected),max(abs(fast$cc-slow$cc))<1e-12)
  ols<-codex_ols(y,X);reference<-lm.fit(cbind(1,X),y)
  stopifnot(max(abs(c(ols$intercept,ols$beta)-reference$coefficients))<1e-10,
    abs(ols$rss-sum(reference$residuals^2))<1e-9)
  stopifnot(!codex_ols(y,cbind(X,X[,1]))$ok,!codex_ols(y[1:20],X[1:20,])$ok,
    inherits(try(codex_sics(y,cbind(X,X[,1]),8),silent=TRUE),"try-error"))
  no_predictors<-matrix(numeric(),length(y),0)
  stopifnot(codex_ols(y,no_predictors)$ok,
    codex_segment_fit(y,no_predictors,c(101L,201L))$ok)
  dat<-codex_generate(codex_config(),81L)
  stopifnot(length(dat$support)==12L,max(abs(crossprod(dat$Q,dat$Q)-diag(ncol(dat$Q))))<1e-10)
  active_second<-floor(2*dat$configuration$pz/5)+1L
  stopifnot(abs(mean(dat$truth[,active_second])-(-.00125))<1e-12)
  equal_thirds<-codex_generate(codex_config(T=600L),81L)
  stopifnot(abs(mean(equal_thirds$truth[,active_second]))<1e-12)
  reversal<-codex_generate(codex_config(scenario="sign_reversal",breaks=201L),81L)
  constant<-codex_generate(codex_config(scenario="target_constant",breaks=201L),81L)
  stopifnot(identical(reversal$X,constant$X),mean(reversal$truth[,5L])==0,
    all(constant$truth[,5L]==1))
  dense<-codex_generate(codex_config(scenario="dense_cointegration"),81L)
  stopifnot(length(dense$support)==24L)
  no_break<-codex_generate(codex_config(breaks=integer(),scenario="support_change"),81L)
  stopifnot(length(no_break$breaks)==0L)
  cfg<-codex_config(penalty="variance_rss")
  dat<-codex_generate(cfg,91L);out<-codex_pipeline(dat)
  cfg$y_scale<-10;scaled<-codex_pipeline(codex_generate(cfg,91L))
  stopifnot(identical(out$selected,scaled$selected),identical(out$breaks,scaled$breaks),
    identical(out$sets,scaled$sets),max(abs(scaled$path-10*out$path))<1e-8)
  exact<-list(selected=dat$support,breaks=dat$breaks,path=dat$truth)
  met<-codex_metrics(dat,exact)
  stopifnot(met$ssp==1,met$exact_screen==1,met$correct_m==1,met$hd==0,
    met$coefficient_path_mse==0,met$support_path_exact==1)
  legacy_file<-file.path(script_directory,"..","..","SICS Submitted Version 2026-06",
    "Simulation and Examples","T500 - m2.R")
  historical<-readLines(legacy_file,warn=FALSE)
  first<-which(grepl("^  BIC <- function",historical));last<-which(grepl("^  reg_sigma <- function",historical))+2L
  stopifnot(length(first)==1L,length(last)==1L)
  legacy<-new.env(parent=baseenv());legacy$num_samples<-300;legacy$h_T<-31;legacy$lambda_b<-1
  eval(parse(text=historical[first:last]),envir=legacy)
  stopifnot(isTRUE(all.equal(legacy$reg_beta(X,y),codex_legacy_reg_beta(X,y),tolerance=0)),
    isTRUE(all.equal(legacy$reg_sigma(X,y,300),codex_legacy_reg_sigma(X,y,300),tolerance=0)),
    identical(legacy$breve_S(c(1,100)),codex_legacy_breve_S(c(1,100),300,31)),
    identical(legacy$BIC(2,4,20),codex_legacy_BIC(2,4,300)))
  # Failures in any case are implementation failures, not silently filtered replicates.
  for(comment in c("Major02","Major04","Major06","Major07","Major10","Major13",
    "Major14","Major15","Major16","Major17","Major18","Major19")) {
    cases<-codex_cases(comment)
    stopifnot(!anyDuplicated(vapply(cases,function(x)x$configuration$id,character(1))))
    for(case in cases) {
      generated<-codex_generate(case$configuration,7L)
      stopifnot(all(is.finite(generated$y)),all(is.finite(generated$X)))
    }
  }
  case<-codex_case(codex_config(id="restart_unit_test"),c("sics","block_sics"),"screen")
  root<-file.path(script_directory,"results","unit_tests",paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  one<-codex_run_case(case,"unit",2L,"test",file.path(script_directory,"new_sics_functions.R"),root)
  two<-codex_run_case(case,"unit",2L,"test",file.path(script_directory,"new_sics_functions.R"),root)
  stopifnot(one$counts["computed"]==4L,two$counts["computed"]==0L,two$counts["resumed"]==4L,
    one$counts["failed"]==0L,two$counts["failed"]==0L)
  record<-codex_read_record(file.path(one$directory,"rep_000001_sics.rds"))
  codex_validate_record(record,one$signature,"unit","restart_unit_test",1L,530001L,"sics")
  wrong<-record;wrong$replication<-2L
  stopifnot(inherits(try(codex_validate_record(wrong,one$signature,"unit","restart_unit_test",1L,530001L,"sics"),silent=TRUE),"try-error"))
  independent<-codex_test_comparators()
  codex_write_record(file.path(root,"unit_test_result.rds"),list(status="passed",at_utc=codex_time_utc(),
    module_sha256=digest::digest(file=file.path(script_directory,"new_sics_functions.R"),algo="sha256"),
    comparator_checks=independent,
    checks=c("SVD versus leave-one-out", "OLS versus lm.fit", "rank/df guards", "cointegration/support",
      "variance-normalized scale invariance", "exact metric identities", "four legacy elementary functions exact",
      "all registry DGPs finite", "immutable restart skips identical results", "checkpoint identity rejects foreign replication",
      "nonoverlapping phase seed intervals", "Wilson endpoints", "Bai-Perron exhaustive fixed-break RSS", "SLasso KKT")))
  cat("All deterministic and restart tests PASSED. Not a Monte Carlo performance conclusion.\n")
  invisible(TRUE)
}

codex_bai_perron <- function(y,X,cfg) {
  codex_assert(requireNamespace("strucchange",quietly=TRUE),"strucchange is required")
  minimum<-max(ncol(X)+2L,ceiling(cfg$Ch*cfg$h))
  cap<-min(cfg$M,floor(length(y)/minimum)-1L)
  codex_assert(cap>=1L,"No feasible Bai-Perron break")
  # Package's documented convention is LAST observation of the previous regime.
  # Add one to convert to this project's FIRST observation of the new regime.
  panel<-data.frame(y=y,X)
  solution<-strucchange::breakpoints(y~.,data=panel,h=minimum,breaks=cap)
  chosen<-strucchange::breakpoints(solution)$breakpoints
  chosen<-as.integer(chosen[!is.na(chosen)]+1L)
  list(breaks=chosen,order=chosen,rss=solution$RSS(1L,length(y)),ratios=numeric(),
    ratio_fallback=FALSE,method="strucchange BIC dynamic programming",minimum_segment=minimum)
}

codex_slasso <- function(data) {
  codex_assert(requireNamespace("glmnet",quietly=TRUE),"glmnet is required")
  y<-data$y;X<-data$X;T<-length(y);p<-ncol(X)
  # New stated tuning protocol: ten contiguous blocks, Gaussian squared loss,
  # lambda.min, centered/scaled predictors, unpenalized intercept. No break model.
  folds<-pmin(10L,as.integer(floor((seq_len(T)-1L)*10L/T))+1L)
  fit<-glmnet::cv.glmnet(X,y,alpha=1,standardize=TRUE,intercept=TRUE,
    foldid=folds,type.measure="mse",nlambda=100,parallel=FALSE)
  codex_assert(fit$glmnet.fit$jerr==0,"SLasso solver did not fully converge")
  coefficients<-as.numeric(coef(fit,s="lambda.min"));selected<-which(coefficients[-1]!=0)
  list(selected=selected,breaks=integer(),path=matrix(coefficients[-1],T,p,byrow=TRUE),
    intercepts=rep(coefficients[1],T),sets=list(selected),
    rcrs=list(order=integer(),rss=sum((y-drop(cbind(1,X)%*%coefficients))^2),
      ratios=numeric(),ratio_fallback=FALSE),lambda=fit$lambda.min,
    method="Standardized Lasso; declared blocked-CV implementation, not an archived MS replication")
}

codex_test_comparators <- function() {
  # Independent small-sample checks, not Monte Carlo performance evidence.
  set.seed(517L);T<-72L;x<-rnorm(T)
  y<-1+x*rep(c(1.4,-1,2),each=24)+.02*rnorm(T)
  minimum<-10L
  package_fit<-strucchange::breakpoints(y~x,h=minimum,breaks=2L)
  reference_rss<-function(breaks) {
    points<-c(1L,breaks,T+1L)
    sum(vapply(seq_len(length(points)-1L),function(j) {
      at<-seq.int(points[j],points[j+1L]-1L)
      sum(lm.fit(cbind(1,x[at]),y[at])$residuals^2)
    },numeric(1)))
  }
  one_options<-seq.int(minimum+1L,T+1L-minimum)
  one_min<-min(vapply(one_options,reference_rss,numeric(1)))
  two_min<-Inf
  for(left in seq.int(minimum+1L,T+1L-2L*minimum))
    for(right in seq.int(left+minimum,T+1L-minimum))two_min<-min(two_min,reference_rss(c(left,right)))
  bp_one<-as.integer(strucchange::breakpoints(package_fit,breaks=1L)$breakpoints+1L)
  bp_two<-as.integer(strucchange::breakpoints(package_fit,breaks=2L)$breakpoints+1L)
  errors<-c(abs(reference_rss(bp_one)-one_min),abs(reference_rss(bp_two)-two_min))
  stopifnot(max(errors)<1e-8)
  adapter<-codex_bai_perron(y,matrix(x,ncol=1),codex_config(T=T,h=8L,Ch=1.25,M=2L))
  stopifnot(identical(adapter$breaks,c(25L,49L)))
  dat<-codex_generate(codex_config(T=160L,pz=10L,pw=10L,rF=4L,breaks=integer()),928L)
  fit<-codex_slasso(dat);beta<-fit$path[1,]
  xc<-sweep(dat$X,2,colMeans(dat$X),"-");scale<-sqrt(colMeans(xc^2))
  residual<-dat$y-fit$intercepts-drop(dat$X%*%beta)
  gradient<-drop(crossprod(sweep(xc,2,scale,"/"),residual))/length(dat$y)
  selected<-which(beta!=0);inactive<-which(beta==0)
  violation<-max(c(abs(mean(residual)),if(length(selected))abs(gradient[selected]-fit$lambda*sign(beta[selected])) else 0,
    if(length(inactive))pmax(abs(gradient[inactive])-fit$lambda,0) else 0))
  stopifnot(violation<1e-3*max(1,fit$lambda))
  list(bp_max_RSS_error=max(errors),bp_first_new_regime_indices=adapter$breaks,
    standardized_lasso_max_KKT_violation=violation,
    limitation="Implementation checks only; SLasso tuning is declared blocked CV, not verified original MS replication")
}

codex_review_summary_main <- function(script_directory,args=commandArgs(trailingOnly=TRUE)) {
  codex_assert(all(args%in%c("--run")),"Summary accepts only --run")
  root<-file.path(script_directory,"results")
  manifests<-list.files(root,pattern="^manifest[.]rds$",recursive=TRUE,full.names=TRUE)
  manifests<-manifests[!grepl("/unit_tests/",gsub("\\\\","/",manifests))]
  cat("Existing experiment manifests:",length(manifests),"; no simulation is repeated by this summary entry.\n")
  if(!"--run"%in%args)return(invisible(manifests))
  output<-lapply(manifests,function(path) {
    manifest<-codex_read_record(path)
    list(specification=manifest$specification,summary=codex_summarize_directory(dirname(path)))
  })
  directory<-file.path(root,"Minor10",paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  codex_write_record(file.path(directory,"summary.rds"),output)
  jsonlite::write_json(output,file.path(directory,"summary.json"),auto_unbox=TRUE,pretty=TRUE,na="null",digits=16)
  cat("Saved checked summaries:",directory,"\n")
  invisible(output)
}

# Tu-Xie (2023), equations (2.7), (2.9), (2.11), (2.14), Section 4.1.
# A new implementation, NOT author-supplied replication code. The literal
# displayed objectives have no additional intercept and no standardization.
# Numerical column scaling below changes the OLS solver, not its estimand.
new_tx_ols <- function(y,X,tolerance=1e-10) {
  X <- as.matrix(X); n <- length(y); p <- ncol(X)
  if(nrow(X)!=n || any(!is.finite(X)) || any(!is.finite(y)))
    return(list(ok=FALSE,reason="nonfinite_or_shape"))
  if(n<=p || p<1L) return(list(ok=FALSE,reason="insufficient_df"))
  scales <- sqrt(colSums(X^2))
  if(any(!is.finite(scales)) || any(scales==0)) return(list(ok=FALSE,reason="zero_column"))
  normalized <- sweep(X,2,scales,"/")
  q <- qr(normalized,tol=tolerance,LAPACK=FALSE)
  if(q$rank<p) return(list(ok=FALSE,reason="rank_deficient"))
  condition <- rcond(qr.R(q))
  if(!is.finite(condition) || condition<tolerance)
    return(list(ok=FALSE,reason="ill_conditioned",rcond=condition))
  beta <- drop(qr.coef(q,y))/scales
  residual <- drop(y-X%*%beta)
  list(ok=TRUE,beta=beta,residual=residual,rss=sum(residual^2),
       df=n-p,rank=p,rcond=condition)
}

new_tx_segments <- function(y,X,breaks=integer(),tolerance=1e-10) {
  X <- as.matrix(X); n <- length(y)
  codex_assert(is.numeric(breaks) && all(is.finite(breaks)) && all(breaks==as.integer(breaks)) &&
    identical(as.integer(breaks),sort(unique(as.integer(breaks)))) &&
    all(breaks>1L & breaks<=n),"TX breaks must be distinct sorted first-new-regime dates")
  points <- c(1L,as.integer(breaks),n+1L)
  fits <- vector("list",length(points)-1L)
  for(i in seq_along(fits)) {
    at <- seq.int(points[i],points[i+1L]-1L)
    fits[[i]] <- new_tx_ols(y[at],X[at,,drop=FALSE],tolerance)
    codex_assert(fits[[i]]$ok,paste("TX infeasible segment",i,fits[[i]]$reason))
  }
  list(breaks=as.integer(breaks),points=points,fits=fits,
       rss=sum(vapply(fits,`[[`,numeric(1),"rss")))
}

new_tx_ic <- function(rss,n,p,break_count,eta=0) {
  codex_assert(length(rss)==1L && is.finite(rss) && rss>0,
    "TX logarithmic IC requires strictly positive finite RSS")
  n*log(rss/n)+p*break_count*(log(n)+2*eta*log(n*p))
}

new_tx_gfrs <- function(y,X,epsilon=.05,tolerance=1e-10) {
  X <- as.matrix(X); n <- length(y); p <- ncol(X)
  codex_assert(is.finite(epsilon) && epsilon>0 && epsilon<.5,"Invalid TX epsilon")
  eta <- 1-log(n)/(3*log(n*p))
  current <- new_tx_segments(y,X,tolerance=tolerance)
  current_ic <- new_tx_ic(current$rss,n,p,0L,eta)
  history <- list(); selected_order <- integer(); reason <- "no_admissible_candidate"
  repeat {
    dates <- seq.int(2L,n)
    for(anchor in c(1L,current$breaks,n)) dates <- dates[abs(dates-anchor)>n*epsilon]
    candidates <- list(); scores <- rep(Inf,length(dates))
    for(j in seq_along(dates)) {
      date <- dates[j]; segment <- findInterval(date,current$points)
      left <- seq.int(current$points[segment],date-1L)
      right <- seq.int(date,current$points[segment+1L]-1L)
      a <- new_tx_ols(y[left],X[left,,drop=FALSE],tolerance)
      b <- new_tx_ols(y[right],X[right,,drop=FALSE],tolerance)
      ok <- isTRUE(a$ok) && isTRUE(b$ok)
      if(ok) scores[j] <- current$rss-current$fits[[segment]]$rss+a$rss+b$rss
      candidates[[j]] <- list(date=date,segment=segment,ok=ok,
        left_reason=if(a$ok)NA_character_ else a$reason,
        right_reason=if(b$ok)NA_character_ else b$reason,rss=scores[j])
    }
    if(!any(is.finite(scores))) {
      history[[length(history)+1L]] <- list(before=current$breaks,old_rss=current$rss,
        old_ic=current_ic,candidates=candidates,accepted=FALSE,reason=reason)
      break
    }
    j <- which.min(scores) # chronological enumeration gives earliest exact tie
    proposed <- sort(c(current$breaks,dates[j]))
    proposed_ic <- new_tx_ic(scores[j],n,p,length(proposed),eta)
    accepted <- proposed_ic<=current_ic
    history[[length(history)+1L]] <- list(before=current$breaks,old_rss=current$rss,
      old_ic=current_ic,candidates=candidates,proposed=dates[j],new_rss=scores[j],
      new_ic=proposed_ic,accepted=accepted)
    if(!accepted) { reason <- "EBIC_increased"; break }
    selected_order <- c(selected_order,as.integer(dates[j]))
    current <- new_tx_segments(y,X,as.integer(proposed),tolerance)
    codex_assert(abs(current$rss-scores[j])<1e-8*max(1,current$rss),"TX local/global RSS mismatch")
    current_ic <- new_tx_ic(current$rss,n,p,length(proposed),eta)
  }
  list(breaks=current$breaks,order=selected_order,fit=current,history=history,
       epsilon=epsilon,eta=eta,stop_reason=reason)
}

new_tx_design <- function(X,breaks=integer()) {
  X <- as.matrix(X); n <- nrow(X)
  codex_assert(is.numeric(breaks) && all(is.finite(breaks)) && all(breaks==as.integer(breaks)) &&
    identical(as.integer(breaks),sort(unique(as.integer(breaks)))) &&
    all(breaks>1 & breaks<=n),"TX cumulative design dates invalid")
  result <- X
  for(date in breaks) result <- cbind(result,X*as.numeric(seq_len(n)>=date))
  result
}

new_tx_bea <- function(y,X,breaks,tolerance=1e-10) {
  X <- as.matrix(X); n <- length(y); p <- ncol(X)
  current <- new_tx_segments(y,X,breaks,tolerance)
  current_ic <- new_tx_ic(current$rss,n,p,length(breaks))
  history <- list()
  while(length(current$breaks)) {
    rss <- ic <- numeric(length(current$breaks))
    for(j in seq_along(current$breaks)) {
      fit <- new_tx_segments(y,X,current$breaks[-j],tolerance)
      rss[j] <- fit$rss; ic[j] <- new_tx_ic(rss[j],n,p,length(current$breaks)-1L)
    }
    j <- which.min(ic); accepted <- ic[j]<=current_ic
    history[[length(history)+1L]] <- list(before=current$breaks,old_rss=current$rss,
      old_ic=current_ic,deleted=current$breaks[j],candidate_rss=rss,candidate_ic=ic,accepted=accepted)
    if(!accepted) break
    current <- new_tx_segments(y,X,current$breaks[-j],tolerance); current_ic <- ic[j]
  }
  list(breaks=current$breaks,fit=current,bic=current_ic,history=history)
}

new_tx_agl <- function(y,X,breaks,gamma=1,tolerance=1e-10,
                       solver_tolerance=1e-14,kkt_tolerance=1e-6) {
  codex_assert(requireNamespace("gglasso",quietly=TRUE),"gglasso is required for TX AGL")
  X <- as.matrix(X); n <- length(y); p <- ncol(X); m <- length(breaks)
  codex_assert(gamma>0 && is.finite(gamma),"Invalid TX adaptive exponent")
  base <- new_tx_ols(y,X,tolerance)
  codex_assert(base$ok,paste("TX baseline failure",base$reason))
  if(m==0L) return(list(breaks=integer(),reason="no_GFRS_candidates",base=base))
  design <- new_tx_design(X,breaks)
  initial <- new_tx_ols(y,design,tolerance)
  codex_assert(initial$ok,paste("TX initial cumulative OLS failure",initial$reason))
  initial_blocks <- matrix(initial$beta,p,m+1L)
  initial_norms <- sqrt(colSums(initial_blocks[,-1L,drop=FALSE]^2))
  eligible <- which(initial_norms>0)
  # An exactly zero initial group has infinite adaptive weight and is constrained
  # to zero, not replaced by a tunable weight floor or silently regularized.
  if(!length(eligible)) return(list(breaks=integer(),reason="all_initial_jumps_exactly_zero",initial=initial))
  weights <- initial_norms[eligible]^(-gamma)
  codex_assert(all(is.finite(weights) & weights>0),"TX adaptive group weights overflow")
  columns <- unlist(lapply(eligible,function(g)seq.int(g*p+1L,(g+1L)*p)))
  jumps <- design[,columns,drop=FALSE]
  baseline_qr <- qr(sweep(X,2,sqrt(colSums(X^2)),"/"),tol=tolerance,LAPACK=FALSE)
  residualized_jumps <- qr.resid(baseline_qr,jumps)
  residualized_y <- qr.resid(baseline_qr,y)
  gradients_at_null <- matrix(2*drop(crossprod(jumps,base$residual))/n,p,length(eligible))
  lambda_max <- max(sqrt(colSums(gradients_at_null^2))/weights)
  if(lambda_max==0) return(list(breaks=integer(),reason="zero_jump_gradient",initial=initial))
  codex_assert(is.finite(lambda_max) && lambda_max>0,"TX lambda_max invalid")
  lambda <- exp(seq(log(lambda_max),log(lambda_max*1e-4),length.out=40L))
  fit <- gglasso::gglasso(x=residualized_jumps,y=residualized_y,
    group=rep(seq_along(eligible),each=p),pf=weights,loss="ls",lambda=lambda/2,
    intercept=FALSE,eps=solver_tolerance,maxit=1000000L,
    dfmax=length(eligible)+1L,pmax=length(eligible))
  codex_assert(fit$jerr==0 && length(fit$lambda)==40L,"TX AGL solver did not return the complete path")
  jump_coefficients <- as.matrix(fit$beta)
  # At lambda_max the analytically verified solution has all jumps exactly zero.
  # Save, then check, the solver endpoint; use the exact endpoint to avoid calling
  # a solver's rounding-sized nonzero group an additional break.
  solver_endpoint <- jump_coefficients[,1L]
  jump_coefficients[,1L] <- 0
  theta <- matrix(0,p*(m+1L),40L)
  theta[columns,] <- jump_coefficients
  support <- vector("list",40L); bic <- rss <- numeric(40L)
  kkt <- raw_kkt <- objective <- numeric(40L)
  for(l in seq_len(40L)) {
    base_at_lambda <- new_tx_ols(y-drop(jumps%*%jump_coefficients[,l]),X,tolerance)
    codex_assert(base_at_lambda$ok,"TX conditional base fit failed")
    theta[seq_len(p),l] <- base_at_lambda$beta
    residual <- drop(y-design%*%theta[,l])
    gradient <- matrix(2*drop(crossprod(design,residual))/n,p,m+1L)
    violations <- abs(gradient[,1L])/max(1,max(abs(2*crossprod(X,y)/n)))
    raw_violations <- abs(gradient[,1L])
    for(j in seq_along(eligible)) {
      g <- eligible[j]; beta_g <- theta[seq.int(g*p+1L,(g+1L)*p),l]
      norm_g <- sqrt(sum(beta_g^2)); gradient_g <- gradient[,g+1L]
      violation <- if(norm_g>0) sqrt(sum((gradient_g-lambda[l]*weights[j]*beta_g/norm_g)^2)) else
        max(0,sqrt(sum(gradient_g^2))-lambda[l]*weights[j])
      raw_violations <- c(raw_violations,violation)
      violations <- c(violations,violation/max(1,lambda[l]*weights[j],sqrt(sum(gradient_g^2))))
    }
    kkt[l] <- max(violations); raw_kkt[l] <- max(raw_violations)
    codex_assert(kkt[l]<=kkt_tolerance,paste("TX AGL KKT failure at grid point",l,kkt[l]))
    blocks <- matrix(theta[,l],p,m+1L)
    selected_groups <- which(colSums(blocks[,-1L,drop=FALSE]^2)>0)
    support[[l]] <- as.integer(breaks[selected_groups])
    refit <- new_tx_segments(y,X,support[[l]],tolerance)
    rss[l] <- refit$rss
    bic[l] <- log(rss[l]/n)+log(n)/n*p*(length(support[[l]])+1L)
    objective[l] <- sum(residual^2)/n+lambda[l]*sum(weights*sqrt(colSums(blocks[,eligible+1L,drop=FALSE]^2)))
  }
  chosen <- which.min(bic) # descending grid: largest lambda in an exact BIC tie
  endpoint_difference <- max(abs(solver_endpoint))
  codex_assert(endpoint_difference<=1e-5*max(1,max(abs(initial$beta))),
    "TX solver disagrees materially with the analytic lambda_max endpoint")
  list(breaks=support[[chosen]],chosen=chosen,lambda=lambda,package_lambda=lambda/2,
    lambda_max=lambda_max,initial=initial,initial_group_norms=initial_norms,
    eligible_groups=eligible,weights=weights,theta=theta,support=support,
    refit_rss=rss,bic=bic,objective=objective,kkt_relative=kkt,kkt_absolute=raw_kkt,
    solver_endpoint=solver_endpoint,analytic_endpoint_difference=endpoint_difference,
    baseline_unpenalized=TRUE,additional_intercept=FALSE,
    normalization="RSS/T + lambda * weighted group norms; exact baseline projection")
}

new_tx_alasso <- function(y,X,lambda,gamma=1,tolerance=1e-10,
                          solver_tolerance=1e-12,kkt_tolerance=1e-6) {
  codex_assert(requireNamespace("glmnet",quietly=TRUE),"glmnet is required for TX ALasso")
  X <- as.matrix(X); n <- length(y); p <- ncol(X)
  codex_assert(length(lambda)>0 && all(is.finite(lambda) & lambda>0) &&
    all(diff(lambda)<=0),"TX ALasso lambda must be a positive descending raw-RSS grid")
  initial <- new_tx_ols(y,X,tolerance)
  codex_assert(initial$ok,paste("TX ALasso initial OLS failure",initial$reason))
  codex_assert(gamma>0 && is.finite(gamma),"Invalid TX ALasso adaptive exponent")
  eligible <- which(abs(initial$beta)>0)
  weights <- abs(initial$beta[eligible])^(-gamma)
  codex_assert(all(is.finite(weights) & weights>0),"TX coordinate weights overflow")
  coefficients <- matrix(0,p,length(lambda)); package_lambda <- numeric()
  if(length(eligible)==1L) {
    j <- eligible[1]; xy <- sum(X[,j]*y); xx <- sum(X[,j]^2)
    coefficients[j,] <- sign(xy)*pmax(abs(xy)-lambda*weights[1]/2,0)/xx
  } else if(length(eligible)>1L) {
    package_lambda <- lambda*sum(weights)/(2*n*length(eligible))
    codex_assert(all(is.finite(package_lambda) & package_lambda>0),"TX glmnet lambda overflow")
    fit <- glmnet::glmnet(X[,eligible,drop=FALSE],y,alpha=1,
      lambda=package_lambda,penalty.factor=weights,standardize=FALSE,intercept=FALSE,
      thresh=solver_tolerance,maxit=1000000L,dfmax=length(eligible)+1L,pmax=length(eligible))
    codex_assert(fit$jerr==0 && length(fit$lambda)==length(lambda),"TX ALasso solver returned an incomplete path")
    coefficients[eligible,] <- as.matrix(fit$beta)
  }
  kkt <- objective <- numeric(length(lambda)); polish <- vector("list",length(lambda))
  for(l in seq_along(lambda)) {
    if(length(eligible)) {
      polish[[l]] <- new_tx_lasso_polish(y,X[,eligible,drop=FALSE],weights,lambda[l],
        coefficients[eligible,l],kkt_tolerance/10)
      coefficients[eligible,l] <- polish[[l]]$beta
    }
    residual <- drop(y-X%*%coefficients[,l])
    gradient <- 2*drop(crossprod(X[,eligible,drop=FALSE],residual))
    violation <- numeric(length(eligible))
    for(j in seq_along(eligible)) {
      beta_j <- coefficients[eligible[j],l]
      raw <- if(beta_j!=0) abs(gradient[j]-lambda[l]*weights[j]*sign(beta_j)) else
        max(0,abs(gradient[j])-lambda[l]*weights[j])
      violation[j] <- raw/max(1,abs(gradient[j]),lambda[l]*weights[j])
    }
    kkt[l] <- max(c(0,violation))
    codex_assert(kkt[l]<=kkt_tolerance,paste("TX ALasso KKT failure at grid point",l,kkt[l]))
    objective[l] <- sum(residual^2)+lambda[l]*sum(weights*abs(coefficients[eligible,l]))
  }
  list(coefficients=coefficients,initial=initial,eligible=eligible,weights=weights,
       lambda=lambda,package_lambda=package_lambda,kkt_relative=kkt,objective=objective,
       polish=polish,
       additional_intercept=FALSE,standardize=FALSE,
       normalization="Raw segment RSS + lambda * weighted absolute coefficients")
}

new_tx_lasso_polish <- function(y,X,weights,lambda,beta,kkt_tolerance=1e-7,max_sweeps=5000L) {
  # Optimize exactly the SAME raw-RSS weighted L1 objective. glmnet's internal
  # stopping scale can leave appreciable original-unit gradients for integrated
  # regressors. An active-face Newton correction followed, when needed, by
  # cyclic coordinate descent certifies the original KKT system. No support
  # is protected from entry or exit and no KKT acceptance tolerance is relaxed.
  X <- as.matrix(X); p <- ncol(X)
  scale <- sqrt(colSums(X^2)); xs <- sweep(X,2,scale,"/")
  gram <- crossprod(xs); xy <- drop(crossprod(xs,y))
  penalty <- lambda*weights/(2*scale); b <- beta*scale
  before <- NA_real_; initial_beta <- beta
  for(sweep in seq.int(0L,max_sweeps)) {
    residual <- drop(y-X%*%(b/scale))
    gradient <- 2*drop(crossprod(X,residual)); beta <- b/scale
    violation <- numeric(p)
    for(j in seq_len(p)) {
      raw <- if(beta[j]!=0) abs(gradient[j]-lambda*weights[j]*sign(beta[j])) else
        max(0,abs(gradient[j])-lambda*weights[j])
      violation[j] <- raw/max(1,abs(gradient[j]),lambda*weights[j])
    }
    if(sweep==0L) before <- max(violation)
    if(max(violation)<=kkt_tolerance) return(list(beta=beta,sweeps=sweep,
      relative_kkt_before=before,relative_kkt_after=max(violation),
      max_coefficient_adjustment=max(abs(beta-initial_beta)),
      support_changed=!identical(which(beta!=0),which(initial_beta!=0))))
    active <- which(b!=0)
    if(length(active)) {
      correction <- try(solve(gram[active,active,drop=FALSE],
        xy[active]-penalty[active]*sign(b[active]),tol=0),silent=TRUE)
      if(!inherits(correction,"try-error") && all(is.finite(correction)) &&
        all(sign(correction)==sign(b[active]))) b[active] <- correction
    }
    for(j in seq_len(p)) {
      partial <- xy[j]-sum(gram[j,]*b)+gram[j,j]*b[j]
      b[j] <- sign(partial)*max(abs(partial)-penalty[j],0)/gram[j,j]
    }
  }
  stop("TX original-unit ALasso KKT polish did not converge",call.=FALSE)
}

new_tx_alasso_cv <- function(y,X,c_grid,T_reference=length(y),fold_count=5L,
                             gamma=1,tolerance=1e-10) {
  n <- length(y); X <- as.matrix(X)
  codex_assert(fold_count>=3 && fold_count<=n && T_reference>exp(1),"Invalid TX CV scale/folds")
  codex_assert(length(c_grid)>0 && all(is.finite(c_grid) & c_grid>0),"Invalid TX c grid")
  c_grid <- sort(unique(c_grid),decreasing=TRUE)
  lambda <- c_grid*sqrt(T_reference)/log(log(T_reference))
  folds <- as.integer(ceiling(seq_len(n)/(n/fold_count)))
  loss <- matrix(NA_real_,fold_count,length(c_grid)); records <- vector("list",fold_count)
  for(f in seq_len(fold_count)) {
    validation <- which(folds==f); training <- which(folds!=f)
    fit <- new_tx_alasso(y[training],X[training,,drop=FALSE],lambda,gamma,tolerance)
    prediction <- X[validation,,drop=FALSE]%*%fit$coefficients
    loss[f,] <- colMeans((y[validation]-prediction)^2)
    records[[f]] <- list(training=training,validation=validation,fit=fit,prediction=prediction)
  }
  mean_loss <- colMeans(loss)
  chosen <- which.min(mean_loss)
  list(c=c_grid[chosen],chosen=chosen,c_grid=c_grid,lambda=lambda,
       fold_ids=folds,fold_loss=loss,mean_loss=mean_loss,records=records,
       T_reference=T_reference,
       protocol="Five contiguous folds by default, fold-only OLS weights, equal mean over fold MSEs; explicit caller-supplied original-RSS T scale. No claim of author calibration replication.")
}

new_tx_pipeline <- function(data,c_alasso,epsilon=.05,gamma1=1,gamma2=1,
                            tolerance=1e-10) {
  y <- data$y; X <- as.matrix(data$X); n <- length(y); p <- ncol(X)
  codex_assert(length(c_alasso)==1L && is.finite(c_alasso) && c_alasso>0,
    "TX requires an explicitly calibrated positive c; no implicit default")
  gfrs <- new_tx_gfrs(y,X,epsilon,tolerance)
  agl <- new_tx_agl(y,X,gfrs$breaks,gamma1,tolerance)
  bea <- new_tx_bea(y,X,agl$breaks,tolerance)
  points <- bea$fit$points; path <- matrix(0,n,p)
  sets <- fits <- vector("list",length(points)-1L)
  lambda2 <- c_alasso*sqrt(n)/log(log(n))
  for(i in seq_along(sets)) {
    at <- seq.int(points[i],points[i+1L]-1L)
    fits[[i]] <- new_tx_alasso(y[at],X[at,,drop=FALSE],lambda2,gamma2,tolerance)
    beta <- fits[[i]]$coefficients[,1L]
    path[at,] <- matrix(beta,length(at),p,byrow=TRUE)
    sets[[i]] <- which(beta!=0)
  }
  list(selected=seq_len(p),breaks=bea$breaks,path=path,intercepts=rep(0,n),sets=sets,
       gfrs=gfrs,agl=agl,bea=bea,alasso=fits,c_alasso=c_alasso,lambda2=lambda2,
       method="TX2023 new literal-objective implementation; no extra intercept; external c calibration required",
       screening_note="All input predictors enter the TX break stage; not a SICS screening estimate.")
}

# Mutually computable Major17 designs with a full-rank random-walk block.
# New simulation design, not a reproduction of either paper's DGP. No original
# registered generator is changed. Theoretical scope is stated separately.
new_m17_cases <- function() {
  cases <- list()
  for(TT in c(400L,800L)) for(signal in c("stationary_signal","mixed_signal")) {
    break_options <- if(TT==400L)list(integer(),floor(c(1/3,2/3)*TT)+1L) else
      list(floor(c(1/3,2/3)*TT)+1L)
    for(breaks in break_options) {
      id <- paste0("noncointegrated_",signal,"_T",TT,"_m",length(breaks))
      cases[[length(cases)+1L]] <- codex_config(id=id,T=TT,pz=12L,pw=4L,rF=4L,
        breaks=breaks,scenario=signal,generator="new_m17_noncointegrated_v1",
        ar_coefficient=.5,stationary_innovation_rho=.4,integrated_innovation_rho=.2,
        innovation_variance=2,error_variance=2,
        version="new_m17_comparison_design_v1")
    }
  }
  cases
}

new_m17_generate <- function(configuration,seed) {
  cfg <- configuration; n <- cfg$T; pz <- cfg$pz; pw <- cfg$pw
  codex_assert(identical(cfg$generator,"new_m17_noncointegrated_v1"),"Wrong Major17 generator identity")
  codex_assert(length(seed)==1L && is.finite(seed) && seed==as.integer(seed) && seed>=0,
    "Major17 requires an integer seed")
  codex_assert(pz>=4L && pw>=2L && n>pz+pw+2L &&
    abs(cfg$ar_coefficient)<1 && abs(cfg$stationary_innovation_rho)<1 &&
    abs(cfg$integrated_innovation_rho)<1 && cfg$innovation_variance>0 && cfg$error_variance>0,
    "Invalid Major17 common design")
  codex_assert(cfg$scenario%in%c("stationary_signal","mixed_signal"),"Unknown Major17 signal")
  breaks <- cfg$breaks
  codex_assert(all(is.finite(breaks)) && all(breaks==as.integer(breaks)) &&
    identical(as.integer(breaks),sort(unique(as.integer(breaks)))) && all(breaks>1 & breaks<=n),
    "Invalid Major17 true dates")
  points <- c(1L,as.integer(breaks),n+1L)
  codex_assert(all(diff(points)>pz+pw+1L),"Major17 true segments must admit full-p OLS with an intercept")
  RNGkind("Mersenne-Twister","Inversion","Rejection"); set.seed(as.integer(seed))
  covariance_z <- cfg$innovation_variance*cfg$stationary_innovation_rho^
    abs(outer(seq_len(pz),seq_len(pz),"-"))
  covariance_w <- cfg$innovation_variance*cfg$integrated_innovation_rho^
    abs(outer(seq_len(pw),seq_len(pw),"-"))
  ez <- matrix(rnorm(n*pz),n,pz)%*%chol(covariance_z)
  ew <- matrix(rnorm(n*pw),n,pw)%*%chol(covariance_w)
  noise <- sqrt(cfg$error_variance)*rnorm(n)
  z <- matrix(0,n,pz); previous <- numeric(pz)
  for(t in seq_len(n)) { previous <- cfg$ar_coefficient*previous+ez[t,]; z[t,] <- previous }
  w <- apply(ew,2,cumsum); X <- cbind(z,w)
  beta <- matrix(0,pz+pw,length(points)-1L)
  for(regime in seq_len(ncol(beta))) {
    even <- regime%%2L==0L
    beta[1:4,regime] <- if(even)c(.5,1,1.25,.5) else c(1,.5,.75,1)
    if(cfg$scenario=="mixed_signal") beta[pz+1:2,regime] <-
      if(even)c(.9,-.15) else c(.5,-.4)
  }
  truth <- matrix(0,n,pz+pw)
  for(regime in seq_len(ncol(beta))) {
    at <- seq.int(points[regime],points[regime+1L]-1L)
    truth[at,] <- matrix(beta[,regime],length(at),pz+pw,byrow=TRUE)
  }
  y <- rowSums(X*truth)+noise
  list(y=y,X=X,truth=truth,breaks=as.integer(breaks),
    support=which(colSums(abs(truth))>0),intercept=numeric(n),configuration=cfg,seed=as.integer(seed),
    design=list(beta=beta,points=points,stationary_innovation_covariance=covariance_z,
      integrated_innovation_covariance=covariance_w,integrated_loading=diag(pw),
      cointegration_rank_within_integrated_block=0L,
      note="The full-rank I(1) block has no nonzero stationary combination. The stationary-signal case sets its response coefficients to zero; mixed-signal response is I(1) within regimes. Mutual computability is not a joint strong-theorem claim."))
}

new_tx_calibration_trial <- function(data,c_grid) {
  # EXPLICIT oracle-assisted external SIMULATION calibration only. True dates
  # are used here on independent calibration data, never in the performance
  # pipeline. Pool each held-out squared error once (not equal regime weights).
  # This extension is not claimed to be the authors' multi-regime calibration.
  n <- length(data$y); X <- as.matrix(data$X)
  c_grid <- sort(unique(c_grid),decreasing=TRUE)
  points <- c(1L,data$breaks,n+1L); total_sse <- numeric(length(c_grid)); total_n <- 0L
  records <- vector("list",length(points)-1L)
  for(regime in seq_along(records)) {
    at <- seq.int(points[regime],points[regime+1L]-1L)
    cv <- new_tx_alasso_cv(data$y[at],X[at,,drop=FALSE],c_grid,T_reference=n)
    squared_error <- matrix(NA_real_,length(at),length(c_grid)); visits <- integer(length(at))
    for(f in seq_along(cv$records)) {
      held_out <- cv$records[[f]]$validation
      squared_error[held_out,] <- (data$y[at[held_out]]-cv$records[[f]]$prediction)^2
      visits[held_out] <- visits[held_out]+1L
    }
    codex_assert(all(visits==1L) && all(is.finite(squared_error)),"TX calibration fold coverage failure")
    total_sse <- total_sse+colSums(squared_error); total_n <- total_n+length(at)
    records[[regime]] <- list(at=at,cv=cv,validation_sse=colSums(squared_error),visits=visits)
  }
  codex_assert(total_n==n,"TX calibration observation count mismatch")
  loss <- total_sse/n; chosen <- which.min(loss)
  list(c=c_grid[chosen],chosen=chosen,c_grid=c_grid,loss=loss,records=records,
    T_reference=n,boundary=chosen%in%c(1L,length(c_grid)),
    protocol="Oracle-assisted independent simulation calibration; true boundaries only in calibration, five contiguous folds per regime, training-only adaptive weights, observation-weighted validation loss. Not the TX authors' multi-regime replication.")
}

new_fusion_path <- function(y,X,training=seq_along(y),
  fractions=exp(seq(0,log(1e-4),length.out=40L)),solver_tolerance=1e-12,kkt_tolerance=1e-6) {
  # Same temporal L1 fusion-only objective; sparse residual/epigraph QP.
  # Unobserved gaps are represented by their earliest possible jump date,
  # an exact training-objective convention, not validation-response tuning.
  X <- as.matrix(X); TT <- length(y); p <- ncol(X); b <- p+1L
  codex_assert(nrow(X)==TT && all(is.finite(X)) && all(is.finite(y)),"Invalid fusion data")
  codex_assert(is.numeric(training) && all(is.finite(training)) && all(training==as.integer(training)) &&
    identical(as.integer(training),sort(unique(as.integer(training)))) &&
    all(training>=1L & training<=TT) && length(training)>b,"Invalid fusion training rows")
  fractions <- sort(unique(fractions),decreasing=TRUE)
  codex_assert(length(fractions)>0L && all(is.finite(fractions)) &&
    all(fractions>0 & fractions<=1) && fractions[1L]==1,"Fusion fractions must include null endpoint 1")
  codex_assert(is.finite(solver_tolerance) && solver_tolerance>0 &&
    is.finite(kkt_tolerance) && kkt_tolerance>0,"Invalid fusion tolerances")
  n <- length(training); scales <- if(p)sqrt(colMeans(X[training,,drop=FALSE]^2)) else numeric()
  codex_assert(all(is.finite(scales) & scales>0),"Fusion has zero training RMS predictor")
  B <- cbind(1,if(p)sweep(X,2,scales,"/") else X)
  baseline <- new_tx_ols(y[training],B[training,,drop=FALSE])
  codex_assert(baseline$ok,paste("Fusion baseline failed",baseline$reason))
  obs_gradient <- matrix(0,TT,b)
  obs_gradient[training,] <- 2*B[training,,drop=FALSE]*baseline$residual/n
  tails <- matrix(apply(obs_gradient,2,function(x)rev(cumsum(rev(x)))),TT,b)
  lambda_max <- max(abs(tails[-1L,,drop=FALSE]))
  codex_assert(is.finite(lambda_max) && lambda_max>=0,"Fusion lambda_max invalid")
  lambda <- lambda_max*fractions; L <- length(lambda)
  knots <- c(1L,training[-n]+1L); groups <- findInterval(seq_len(TT),knots)
  q <- (n-1L)*b; nb <- n*b; residual_index <- nb+seq_len(n)
  epi_index <- nb+n+seq_len(q); size <- nb+n+q
  # x = (time-block coefficients, residuals, nonnegative absolute jumps).
  # Equality: B_t theta_t + residual_t = y_t. Two inequalities per jump.
  P <- Matrix::sparseMatrix(i=residual_index,j=residual_index,x=rep(2/n,n),dims=c(size,size))
  A <- Matrix::sparseMatrix(
    i=c(rep(seq_len(n),each=b),seq_len(n),n+seq_len(q),n+seq_len(q),n+seq_len(q),
      n+q+seq_len(q),n+q+seq_len(q),n+q+seq_len(q)),
    j=c(seq_len(nb),residual_index,seq_len(q),seq_len(q)+b,epi_index,
      seq_len(q),seq_len(q)+b,epi_index),
    x=c(as.vector(t(B[training,,drop=FALSE])),rep(1,n),rep(-1,q),rep(1,q),rep(-1,q),
      rep(1,q),rep(-1,q),rep(-1,q)),dims=c(n+2L*q,size))
  rhs <- c(y[training],rep(0,2L*q)); linear <- numeric(size)
  settings <- clarabel::clarabel_control(max_iter=300L,verbose=FALSE,
    tol_gap_abs=solver_tolerance,tol_gap_rel=solver_tolerance,tol_feas=solver_tolerance,
    max_threads=1L,presolve_enable=FALSE)
  solver <- NULL
  # A same-objective lasso polishing representation is built only if needed;
  # it has n by q entries, never a dense q by q Hessian. The QP provides a
  # near-optimal warm start; original KKT certification remains mandatory.
  polishing_design <- NULL; polishing_response <- NULL
  theta <- matrix(0,TT*b,L); prediction <- matrix(0,TT,L)
  objective <- kkt <- numeric(L); diagnostics <- vector("list",L)
  change_rows <- unlist(lapply(knots[-1L],function(date)seq.int((date-1L)*b+1L,date*b)))
  for(l in seq_len(L)) {
    raw_objective <- mean(baseline$residual^2); zero_threshold <- 0
    jumps <- matrix(0,n-1L,b); zeroed_max <- 0
    if(l>1L && lambda_max>0) {
      linear[epi_index] <- lambda[l]
      if(is.null(solver)) solver <- clarabel::clarabel_solver(A=A,b=rhs,q=linear,P=P,
        cones=list(z=as.integer(n),l=as.integer(2L*q)),control=settings)
      else clarabel::solver_update(solver,q=linear)
      solution <- clarabel::solver_solve(solver)
      # Backend status is not a substitute for original-objective certification.
      # AlmostSolved is retained as such, and is only a warm start if its own
      # independently computed primal/dual checks and later full KKT pass.
      codex_assert(solution$status%in%c(2L,5L),paste("Fusion QP invalid warm-start status at grid point",l,
        "status",solution$status,"iterations",solution$iterations))
      codex_assert(all(is.finite(solution$x)),"Nonfinite fusion QP solution")
      px <- as.numeric(P%*%solution$x); atz <- as.numeric(crossprod(A,solution$z))
      ax <- as.numeric(A%*%solution$x)
      stationarity <- px+linear+atz; primal <- ax+solution$s-rhs
      stationarity_relative <- max(abs(stationarity)/pmax(1,abs(px),abs(linear),abs(atz)))
      primal_relative <- max(abs(primal)/pmax(1,abs(ax),abs(solution$s),abs(rhs)))
      dual_cone_relative <- max(pmax(-solution$z[-seq_len(n)],0)/pmax(1,abs(solution$z[-seq_len(n)])))
      primal_cone_relative <- max(pmax(-solution$s[-seq_len(n)],0)/pmax(1,abs(solution$s[-seq_len(n)])))
      codex_assert(all(is.finite(c(stationarity_relative,primal_relative,dual_cone_relative,primal_cone_relative))) &&
        max(stationarity_relative,primal_relative,dual_cone_relative,primal_cone_relative)<=1e-8,
        paste("Fusion QP independent feasibility/stationarity failed",l,solution$status))
      levels <- t(matrix(solution$x[seq_len(nb)],b,n))
      jumps <- levels[-1L,,drop=FALSE]-levels[-n,,drop=FALSE]
      raw_residual <- y[training]-rowSums(B[training,,drop=FALSE]*levels)
      raw_objective <- mean(raw_residual^2)+lambda[l]*sum(abs(jumps))
      # Interior-point solvers represent mathematical zeros approximately.
      # Fixed numerical cleanup is followed by ORIGINAL objective and full-date
      # KKT certification. It is not a performance-selected break-size filter.
      zero_threshold <- 1e-10*max(1,max(abs(levels)))
      # Strictly positive multipliers on BOTH inequalities imply a zero jump
      # by complementary slackness. Tiny primal/dual products alone can leave
      # larger apparent jumps when one multiplier is small; do not interpret
      # those interior-point artifacts as estimated change points.
      dual_margin <- (kkt_tolerance/10000)*max(1,lambda[l])
      dual_interior <- t(matrix(pmin(solution$z[n+seq_len(q)],
        solution$z[n+q+seq_len(q)])>dual_margin,b,n-1L))
      zeroed <- abs(jumps)<=zero_threshold | dual_interior
      if(any(zeroed)) zeroed_max <- max(abs(jumps[zeroed]))
      jumps[zeroed] <- 0
      if(is.null(polishing_design)) {
        Z <- matrix(0,n,q)
        for(j in seq_len(n-1L)) Z[,seq.int((j-1L)*b+1L,j*b)] <-
          B[training,,drop=FALSE]*as.numeric(seq_len(n)>j)
        qr_base <- qr(B[training,,drop=FALSE],tol=1e-10,LAPACK=FALSE)
        polishing_design <- qr.resid(qr_base,Z)
        polishing_response <- qr.resid(qr_base,y[training])
      }
      face_fit <- new_fusion_polish(polishing_response,polishing_design,
        as.vector(t(jumps)),lambda[l],kkt_tolerance/100)
      jumps <- t(matrix(face_fit$beta,b,n-1L))
      codex_assert(max(abs(solution$s*solution$z))<=1e-8*max(1,raw_objective),
        paste("Fusion QP independent complementarity failed",l,solution$status))
      diagnostics[[l]] <- list(status=solution$status,iterations=solution$iterations,
        max_qp_stationarity=max(abs(stationarity)),max_qp_primal=max(abs(primal)),
        qp_stationarity_relative=stationarity_relative,qp_primal_relative=primal_relative,
        qp_dual_cone_relative=dual_cone_relative,qp_primal_cone_relative=primal_cone_relative,
        max_complementarity=max(abs(solution$s*solution$z)),
        original_objective_before_cleanup=raw_objective,
        zero_threshold=zero_threshold,dual_interior_margin=dual_margin,
        strictly_interior_zero_count=sum(dual_interior),max_zeroed_jump=zeroed_max,
        same_objective_face_polish=face_fit[setdiff(names(face_fit),"beta")])
    } else diagnostics[[l]] <- list(status="analytic_no_change",iterations=0L,
      original_objective_before_cleanup=raw_objective,zero_threshold=0,max_zeroed_jump=0)
    offsets <- rbind(numeric(b),jumps)
    for(t in seq.int(2L,n)) offsets[t,] <- offsets[t-1L,]+offsets[t,]
    partial <- rowSums(B*offsets[groups,,drop=FALSE])
    conditional <- new_tx_ols(y[training]-partial[training],B[training,,drop=FALSE])
    codex_assert(conditional$ok,"Fusion QP conditional base failed")
    theta[seq_len(b),l] <- conditional$beta
    theta[change_rows,l] <- as.vector(t(jumps))
    prediction[,l] <- drop(B%*%conditional$beta)+partial
    residual <- y[training]-prediction[training,l]
    obs_gradient[,] <- 0
    obs_gradient[training,] <- 2*B[training,,drop=FALSE]*residual/n
    tails <- matrix(apply(obs_gradient,2,function(x)rev(cumsum(rev(x)))),TT,b)
    gradient <- as.vector(t(tails[-1L,,drop=FALSE]))
    changes <- theta[-seq_len(b),l]; active <- changes!=0
    violation <- pmax(abs(gradient)-lambda[l],0)
    violation[active] <- abs(gradient[active]-lambda[l]*sign(changes[active]))
    base_gradient <- colSums(obs_gradient)
    kkt[l] <- max(abs(base_gradient)/max(1,max(abs(2*crossprod(B[training,,drop=FALSE],y[training])/n))),
      violation/pmax(1,abs(gradient),lambda[l]))
    objective[l] <- mean(residual^2)+lambda[l]*sum(abs(changes))
    codex_assert(kkt[l]<=kkt_tolerance,paste("Fusion QP original-objective KKT failed",l,kkt[l],
      "max zeroed jump",zeroed_max,"QP stationarity",diagnostics[[l]]$max_qp_stationarity,
      "QP primal",diagnostics[[l]]$max_qp_primal,"QP complementarity",diagnostics[[l]]$max_complementarity))
    codex_assert(objective[l]<=raw_objective+1e-8*max(1,raw_objective),
      paste("Fusion numerical cleanup increased original objective excessively",l))
    diagnostics[[l]]$original_objective_after_cleanup <- objective[l]
  }
  list(theta=theta,prediction=prediction,lambda=lambda,fractions=fractions,lambda_max=lambda_max,
    scales=scales,training=as.integer(training),eligible_dates=knots[-1L],
    objective=objective,kkt_relative=kkt,solver_endpoint=rep(0,q),
    solver_passes=sum(vapply(diagnostics,function(x)x$iterations,integer(1))),
    polish=diagnostics,all_dates=seq.int(2L,TT),dimension=b,
    solver_columns=seq_len(q),solver="clarabel sparse time-coefficient residual/epigraph QP",
    normalization="Training RSS/n + lambda sum of absolute time differences of intercept and training-RMS-scaled slopes; no level penalty, statistical ridge, post-selection OLS or performance-selected pruning. Numerical zeros certified against the same objective/KKT; earliest gap interpolation.")
}

# Historical failed backend retained only for diagnosis, never used by the
# current pipeline. Its original source and every failure are also backed up.
new_fusion_glmnet_experimental_path <- function(y,X,training=seq_along(y),
  fractions=exp(seq(0,log(1e-4),length.out=40L)),solver_tolerance=1e-8,kkt_tolerance=1e-6) {
  # Declared new temporal L1 FUSION-ONLY benchmark (not coefficient-level
  # sparsity, group fusion, or an author replication). Objective on training I:
  # RSS_I / |I| + lambda * sum_t ||theta_t - theta_(t-1)||_1,
  # where theta_t = (intercept_t, RMS_j(training) * slope_tj).
  # All dates 2:T are represented; no post-hoc pruning, segment OLS or oracle dates.
  X <- as.matrix(X); T <- length(y); p <- ncol(X); b <- p+1L
  codex_assert(nrow(X)==T && all(is.finite(X)) && all(is.finite(y)),"Invalid fusion data")
  codex_assert(is.numeric(training) && all(is.finite(training)) && all(training==as.integer(training)) &&
    identical(as.integer(training),sort(unique(as.integer(training)))) &&
    all(training>=1L & training<=T) && length(training)>b,"Invalid fusion training rows")
  fractions <- sort(unique(fractions),decreasing=TRUE)
  codex_assert(length(fractions)>0L && all(is.finite(fractions)) &&
    all(fractions>0 & fractions<=1) && fractions[1L]==1,"Fusion fractions must include null endpoint 1")
  n <- length(training); scales <- if(p)sqrt(colMeans(X[training,,drop=FALSE]^2)) else numeric()
  codex_assert(all(is.finite(scales) & scales>0),"Fusion has zero training RMS predictor")
  B <- cbind(1,if(p)sweep(X,2,scales,"/") else X)
  baseline <- new_tx_ols(y[training],B[training,,drop=FALSE])
  codex_assert(baseline$ok,paste("Fusion baseline failed",baseline$reason))
  # Excluding a change constant on all training rows is the exact penalized
  # optimum: absorb it into the unpenalized base, with a zero jump. Interior
  # held-out gaps retain their full date columns in chronological order.
  dates <- seq.int(2L,T)
  eligible_dates <- dates[dates>min(training) & dates<=max(training)]
  Z <- matrix(0,T,length(eligible_dates)*b)
  for(j in seq_along(eligible_dates)) Z[,seq.int((j-1L)*b+1L,j*b)] <-
    B*as.numeric(seq_len(T)>=eligible_dates[j])
  qr_base <- qr(B[training,,drop=FALSE],tol=1e-10,LAPACK=FALSE)
  # Identical training columns in a held-out gap have the same L1 penalty.
  # Sum their coefficients at the earliest date: same training fit and no
  # larger penalty. This fixes the nonunique interpolation convention, not
  # the statistical grid or a validation-response-dependent selection.
  solver_columns <- which(!duplicated(t(Z[training,,drop=FALSE])))
  zr <- qr.resid(qr_base,Z[training,solver_columns,drop=FALSE]); yr <- qr.resid(qr_base,y[training])
  lambda_max <- max(abs(2*crossprod(Z[training,,drop=FALSE],baseline$residual)/n))
  codex_assert(is.finite(lambda_max) && lambda_max>=0,"Fusion lambda_max invalid")
  lambda <- lambda_max*fractions; L <- length(lambda)
  jumps <- matrix(0,ncol(Z),L)
  solver_endpoint <- rep(0,ncol(Z)); solver_passes <- 0L
  if(lambda_max>0) {
    if(ncol(zr)==1L) {
      xy <- sum(zr*yr); xx <- sum(zr^2)
      jumps[solver_columns,] <- sign(xy)*pmax(abs(xy)-n*lambda/2,0)/xx
    } else {
      fit <- glmnet::glmnet(zr,yr,alpha=1,lambda=lambda/2,
        intercept=FALSE,standardize=FALSE,thresh=solver_tolerance,maxit=1000000L,
        dfmax=ncol(zr)+1L,pmax=ncol(zr))
      codex_assert(fit$jerr==0 && length(fit$lambda)==L,"Fusion solver returned an incomplete path")
      jumps[solver_columns,] <- as.matrix(fit$beta); solver_passes <- fit$npasses
    }
    solver_endpoint <- jumps[,1L]
    codex_assert(max(abs(solver_endpoint))<1e-5*max(1,max(abs(baseline$beta))),
      "Fusion solver endpoint differs from the analytic null solution")
    jumps[,1L] <- 0
  }
  theta <- matrix(0,T*b,L); theta_columns <- unlist(lapply(eligible_dates,
    function(date)seq.int((date-1L)*b+1L,date*b)))
  theta[theta_columns,] <- jumps
  prediction <- matrix(0,T,L); kkt <- objective <- numeric(L); polish <- vector("list",L)
  for(l in seq_len(L)) {
    if(l>1L && lambda_max>0) {
      # glmnet is a warm-start provider. Certification is against the same
      # original objective, not its variance-scaled internal stopping rule.
      polish[[l]] <- new_fusion_polish(yr,zr,jumps[solver_columns,l],lambda[l],kkt_tolerance/1000)
      jumps[solver_columns,l] <- polish[[l]]$beta
      theta[theta_columns,l] <- jumps[,l]
    }
    conditional <- new_tx_ols(y[training]-drop(Z[training,,drop=FALSE]%*%jumps[,l]),
      B[training,,drop=FALSE])
    codex_assert(conditional$ok,"Fusion conditional base failed")
    theta[seq_len(b),l] <- conditional$beta
    prediction[,l] <- drop(B%*%conditional$beta+Z%*%jumps[,l])
    residual <- y[training]-prediction[training,l]
    base_gradient <- 2*drop(crossprod(B[training,,drop=FALSE],residual))/n
    jump_gradient <- 2*drop(crossprod(Z[training,,drop=FALSE],residual))/n
    active <- jumps[,l]!=0
    violation <- pmax(abs(jump_gradient)-lambda[l],0)
    violation[active] <- abs(jump_gradient[active]-lambda[l]*sign(jumps[active,l]))
    kkt[l] <- max(abs(base_gradient)/max(1,max(abs(2*crossprod(B[training,,drop=FALSE],y[training])/n))),
      violation/pmax(1,abs(jump_gradient),lambda[l]))
    codex_assert(kkt[l]<=kkt_tolerance,paste("Fusion original-objective KKT failed at",l,kkt[l]))
    objective[l] <- sum(residual^2)/n+lambda[l]*sum(abs(jumps[,l]))
  }
  list(theta=theta,prediction=prediction,lambda=lambda,fractions=fractions,lambda_max=lambda_max,
    scales=scales,training=as.integer(training),eligible_dates=eligible_dates,
    objective=objective,kkt_relative=kkt,solver_endpoint=solver_endpoint,solver_passes=solver_passes,
    polish=polish,
    all_dates=dates,dimension=b,solver_columns=solver_columns,
    normalization="Training RSS/n + lambda sum of absolute time differences of intercept and training-RMS-scaled slopes; no level penalty, ridge, post-pruning or post-OLS.")
}

new_fusion_at <- function(fit,index) {
  codex_assert(length(index)==1L && index==as.integer(index) && index>=1L &&
    index<=ncol(fit$theta),"Invalid fusion grid index")
  b <- fit$dimension; T <- nrow(fit$theta)/b
  changes <- t(matrix(fit$theta[,index],b,T))
  cumulative <- changes
  for(t in seq.int(2L,T)) cumulative[t,] <- cumulative[t-1L,]+changes[t,]
  coefficients <- sweep(cumulative,2,c(1,fit$scales),"/")
  breaks <- as.integer(which(rowSums(abs(changes[-1L,,drop=FALSE]))>0)+1L)
  points <- c(1L,breaks,T+1L); sets <- vector("list",length(points)-1L)
  for(i in seq_along(sets)) sets[[i]] <- which(coefficients[points[i],-1L]!=0)
  list(selected=seq_len(b-1L),breaks=breaks,path=coefficients[,-1L,drop=FALSE],
    intercepts=coefficients[,1L],sets=sets,lambda=fit$lambda[index],fraction=fit$fractions[index],
    method="New temporal L1 fusion-only benchmark; no coefficient-level sparsity claim",
    screening_note="All predictors included; not a screening estimate.")
}

new_fusion_pipeline <- function(data,fold_count=5L,
  fractions=exp(seq(0,log(1e-4),length.out=40L))) {
  T <- length(data$y)
  codex_assert(fold_count>=3L && fold_count==as.integer(fold_count) && fold_count<=T,
    "Invalid fusion fold count")
  folds <- as.integer(ceiling(seq_len(T)/(T/fold_count)))
  validation_sse <- numeric(length(unique(fractions))); visits <- integer(T)
  records <- vector("list",fold_count)
  for(f in seq_len(fold_count)) {
    training <- which(folds!=f); validation <- which(folds==f)
    fit <- new_fusion_path(data$y,data$X,training=training,fractions=fractions)
    squared_errors <- (data$y[validation]-fit$prediction[validation,,drop=FALSE])^2
    validation_sse <- validation_sse+colSums(squared_errors)
    visits[validation] <- visits[validation]+1L
    records[[f]] <- list(training=training,validation=validation,scales=fit$scales,
      lambda_max=fit$lambda_max,lambda=fit$lambda,fractions=fit$fractions,
      validation_predictions=fit$prediction[validation,,drop=FALSE],
      validation_sse=colSums(squared_errors),kkt_relative=fit$kkt_relative,
      solver=fit$solver,solver_diagnostics=fit$polish,
      solver_passes=fit$solver_passes)
  }
  codex_assert(all(visits==1L),"Fusion validation coverage failure")
  chosen <- which.min(validation_sse) # descending fraction: strongest exact tie
  fit <- new_fusion_path(data$y,data$X,fractions=fractions)
  out <- new_fusion_at(fit,chosen)
  out$cv <- list(chosen=chosen,mean_loss=validation_sse/T,fold_ids=folds,records=records,
    protocol="Five contiguous blocks, every held-out SSE weighted once; training-only RMS and lambda_max, tuning fractions not full-data lambdas. No causal forecast claim.")
  out$grid <- list(lambda=fit$lambda,fractions=fit$fractions,lambda_max=fit$lambda_max,
    objective=fit$objective,kkt_relative=fit$kkt_relative,scales=fit$scales,
    solver=fit$solver,solver_diagnostics=fit$polish)
  out
}

new_fusion_polish <- function(y,X,beta,lambda,kkt_tolerance=1e-9,max_sweeps=200L) {
  # Same RSS/n + lambda ||beta||_1 objective; no ridge, weight change, support
  # locking or grid shortening. Only the active Gram is formed (not q-by-q).
  X <- as.matrix(X); n <- length(y); q <- ncol(X)
  scale <- sqrt(colSums(X^2))
  codex_assert(all(is.finite(scale) & scale>0),"Fusion polish has zero/invalid column norm")
  xs <- sweep(X,2,scale,"/"); b <- beta*scale; initial <- beta
  penalty <- n*lambda/(2*scale)
  original_objective <- sum((y-drop(X%*%beta))^2)/n+lambda*sum(abs(beta))
  before <- NA_real_; newton_steps <- 0L; null_reductions <- 0L
  for(sweep in seq.int(0L,max_sweeps)) {
    beta <- b/scale; residual <- y-drop(X%*%beta)
    gradient <- 2*drop(crossprod(X,residual))/n
    violation <- pmax(abs(gradient)-lambda,0)
    active <- which(b!=0)
    if(length(active)) violation[active] <- abs(gradient[active]-lambda*sign(beta[active]))
    relative <- max(violation/pmax(1,abs(gradient),lambda))
    if(sweep==0L) before <- relative
    if(relative<=kkt_tolerance) {
      objective <- sum(residual^2)/n+lambda*sum(abs(beta))
      codex_assert(objective<=original_objective+1e-10*max(1,abs(original_objective)),
        "Fusion polish increased the same objective materially")
      return(list(beta=beta,sweeps=sweep,newton_steps=newton_steps,null_reductions=null_reductions,
        relative_kkt_before=before,relative_kkt_after=relative,
        objective_before=original_objective,objective_after=objective,
        max_coefficient_adjustment=max(abs(beta-initial)),
        support_changed=!identical(which(beta!=0),which(initial!=0))))
    }
    if(sweep==max_sweeps) break
    if(length(active)) {
      # Last-date blocks and held-out gaps can make active columns linearly
      # dependent even without identical raw columns. Move in an active null
      # direction to the first orthant boundary, choosing nonincreasing L1.
      # Fitted values are unchanged (up to the declared numerical rank test).
      # At most n+1 columns are needed to exhibit one dependence; no q^2 array.
      face <- active[seq_len(min(length(active),n+1L))]
      face_x <- xs[,face,drop=FALSE]
      decomposition <- svd(face_x,nu=0L,nv=length(face))
      rank <- sum(decomposition$d>1e-12*max(decomposition$d))
      if(rank<length(face)) {
        direction <- decomposition$v[,rank+1L]
        slope <- sum(penalty[face]*sign(b[face])*direction)
        if(slope>0) direction <- -direction
        crossing <- which(b[face]*direction<0)
        codex_assert(length(crossing)>0,"Fusion null face has no finite descent boundary")
        ratios <- -b[face[crossing]]/direction[crossing]; step <- min(ratios)
        old_objective <- sum((y-drop(xs%*%b))^2)/n+lambda*sum(abs(b/scale))
        b[face] <- b[face]+step*direction
        b[face[crossing[ratios==step]]] <- 0
        new_objective <- sum((y-drop(xs%*%b))^2)/n+lambda*sum(abs(b/scale))
        codex_assert(new_objective<=old_objective+1e-10*max(1,abs(old_objective)),
          "Fusion null-face reduction increased the objective")
        null_reductions <- null_reductions+1L
        next
      }
    }
    if(length(active) && length(active)<=n) {
      active_x <- xs[,active,drop=FALSE]
      correction <- try(solve(crossprod(active_x),
        crossprod(active_x,y)-penalty[active]*sign(b[active]),tol=1e-12),silent=TRUE)
      if(!inherits(correction,"try-error") && all(is.finite(correction))) {
        direction <- drop(correction)-b[active]
        crossing <- which(sign(correction)!=sign(b[active]))
        ratios <- if(length(crossing))-b[active[crossing]]/direction[crossing] else numeric()
        step <- if(length(crossing))min(ratios) else 1
        codex_assert(is.finite(step) && step>=0 && step<=1,"Invalid fusion active-face step")
        b[active] <- b[active]+step*direction
        if(length(crossing)) {
          boundary <- crossing[ratios==step]
          b[active[boundary]] <- 0
        }
        newton_steps <- newton_steps+1L
      }
    }
    # Every coordinate can enter or leave; this also repairs an incorrect warm
    # start support. Normalized columns have unit sum of squares.
    residual <- y-drop(xs%*%b)
    for(j in seq_len(q)) {
      partial <- sum(xs[,j]*residual)+b[j]
      updated <- sign(partial)*max(abs(partial)-penalty[j],0)
      change <- updated-b[j]
      if(change!=0) { residual <- residual-xs[,j]*change; b[j] <- updated }
    }
  }
  stop(paste("Fusion same-objective polish failed after",max_sweeps,"sweeps; relative KKT",relative,
    "initial",before,"active",length(active),"n",n,"q",q,"Newton steps",newton_steps,
    "null reductions",null_reductions),call.=FALSE)
}

# New calibration orchestration. All statistical and reusable logic remains in
# this future unified module. Existing TX/fusion/common-DGP code above is intact.
new_tx_calibration_spec <- function(module_path,entry_path,protocol_path,mode="formal") {
  codex_assert(mode%in%c("formal","finite_check"),"Unknown calibration mode")
  paths <- vapply(list(module_path,entry_path,protocol_path),normalizePath,character(1),
    winslash="/",mustWork=TRUE)
  cases <- new_m17_cases(); finite <- mode=="finite_check"
  if(finite) cases <- cases[1:2]
  replications <- if(finite)2L else 100L
  list(version="new_m17_tx_calibration_v1",mode=mode,comment="Major17_TX_calibration",
    configurations=cases,replications=replications,
    seed_plan=codex_seed_plan(if(finite)"test" else "tuning",replications,
      if(finite)530500L else 1731000L),
    performance_seeds_reserved=codex_seed_plan("final",1000L,3737000L),
    exponent_grid=seq(-3,3,length.out=41L),extension_step=.15,extension_points=14L,
    boundary_count=if(finite)1L else 5L,max_expansions=2L,
    module_path=paths[1L],entry_path=paths[2L],protocol_path=paths[3L],
    module_sha256=digest::digest(file=paths[1L],algo="sha256"),
    entry_sha256=digest::digest(file=paths[2L],algo="sha256"),
    protocol_sha256=digest::digest(file=paths[3L],algo="sha256"),R=R.version.string,
    package_versions=vapply(c("digest","glmnet","gglasso"),function(x)
      as.character(utils::packageVersion(x)),character(1)),
    scope=if(finite)"Four actual calibration trials solely for finite workflow checks; never performance or final c." else
      "Six designs x 100 independent calibration repetitions; true dates used ONLY in this external calibration; requires independent audit before c is frozen.")
}

new_tx_calibration_round_decision <- function(choices,exponent_grid,round_index,
  replications=100L,boundary_count=5L,max_expansions=2L) {
  codex_assert(is.list(choices)&&length(choices)>0L&&!is.null(names(choices))&&
    all(nzchar(names(choices)))&&!anyDuplicated(names(choices)),"Named calibration choices required")
  codex_assert(length(exponent_grid)>1L&&all(is.finite(exponent_grid))&&
    !anyDuplicated(exponent_grid)&&all(diff(exponent_grid)>0),"Invalid calibration exponent grid")
  codex_assert(length(round_index)==1L&&is.finite(round_index)&&round_index==as.integer(round_index)&&
    round_index>=0L&&round_index<=max_expansions&&replications==as.integer(replications)&&
    replications>0L&&boundary_count>=1L&&boundary_count<=replications,"Invalid calibration decision settings")
  c_grid <- rev(10^exponent_grid); rows <- list()
  for(id in names(choices)) {
    selected <- choices[[id]]
    codex_assert(length(selected)==replications&&is.numeric(selected)&&
      all(is.na(selected)|(is.finite(selected)&selected==as.integer(selected)&
        selected>=1L&selected<=length(c_grid))),"Incomplete/invalid calibration choices")
    ok <- !is.na(selected)
    rows[[id]] <- data.frame(case_id=id,attempted=replications,completed=sum(ok),failed=sum(!ok),
      lower_count=sum(selected[ok]==length(c_grid)),upper_count=sum(selected[ok]==1L),
      proposed_c=if(all(ok))median(c_grid[selected]) else NA_real_,stringsAsFactors=FALSE)
  }
  rows <- do.call(rbind,rows); rownames(rows) <- NULL
  lower <- any(rows$lower_count>=boundary_count); upper <- any(rows$upper_count>=boundary_count)
  failures <- sum(rows$failed); next_grid <- NULL
  status <- if(failures>0L) "failed_calibration_round" else if(!lower&&!upper)
    "ready_for_independent_audit" else if(round_index>=max_expansions)
    "unresolved_grid_boundary" else "expand_grid"
  if(status=="expand_grid") {
    next_grid <- sort(c(exponent_grid,
      if(lower)min(exponent_grid)-.15*seq_len(14L),
      if(upper)max(exponent_grid)+.15*seq_len(14L)))
    codex_assert(!anyDuplicated(next_grid)&&all(is.finite(10^next_grid)),"Invalid expanded grid")
  }
  list(status=status,rows=rows,round_index=as.integer(round_index),c_grid=c_grid,
    lower_trigger=lower,upper_trigger=upper,next_exponent_grid=next_grid,
    requires_independent_audit=TRUE,frozen_for_performance=FALSE,
    scope="Median c is a proposal, not an accepted calibration. Failed and boundary trials are retained.")
}

new_tx_calibration_run <- function(specification,output_root) {
  spec <- specification
  expected <- new_tx_calibration_spec(spec$module_path,spec$entry_path,spec$protocol_path,spec$mode)
  codex_assert(identical(spec,expected),"Calibration specification/source differs from its fixed constructor")
  if(spec$mode=="formal") {
    codex_assert(identical(dirname(spec$module_path),dirname(spec$entry_path)),
      "Formal calibration cannot use the isolated development module; freeze/promote the unified module first")
  }
  signature <- digest::digest(spec,algo="sha256")
  directory <- file.path(output_root,paste0(spec$mode,"_",substr(signature,1L,20L)))
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  manifest_path <- file.path(directory,"manifest.rds")
  if(file.exists(manifest_path)) {
    manifest <- codex_read_record(manifest_path)
    codex_assert(identical(manifest$signature,signature)&&identical(manifest$specification,spec),
      "Calibration manifest identity mismatch")
  } else codex_write_record(manifest_path,list(signature=signature,specification=spec,
    created_utc=codex_time_utc(),session=capture.output(sessionInfo())))
  counts <- c(computed=0L,resumed=0L,failed=0L); exponent_grid <- spec$exponent_grid
  for(round_index in seq.int(0L,spec$max_expansions)) {
    c_grid <- rev(10^exponent_grid)
    round_spec <- list(signature=signature,round_index=round_index,c_grid=c_grid)
    round_signature <- digest::digest(round_spec,algo="sha256")
    round_directory <- file.path(directory,paste0("round_",round_index))
    round_path <- file.path(round_directory,"round_plan.rds")
    if(file.exists(round_path)) codex_assert(identical(codex_read_record(round_path),round_spec),
      "Calibration round grid/identity mismatch") else codex_write_record(round_path,round_spec)
    choices <- setNames(vector("list",length(spec$configurations)),
      vapply(spec$configurations,"[[",character(1),"id"))
    for(cfg in spec$configurations) {
      chosen <- rep(NA_integer_,spec$replications)
      for(replication in seq_len(spec$replications)) {
        seed <- as.integer(spec$seed_plan$seed_base+replication)
        identity <- list(signature=round_signature,calibration_signature=signature,
          mode=spec$mode,comment=spec$comment,case_id=cfg$id,replication=as.integer(replication),
          seed=seed,round_index=round_index)
        path <- file.path(round_directory,cfg$id,sprintf("rep_%06d.rds",replication))
        if(file.exists(path)) {
          record <- codex_read_record(path)
          codex_assert(identical(record$identity,identity)&&identical(record$configuration,cfg),
            "Saved calibration repetition has the wrong identity")
          codex_assert(record$status%in%c("complete","failed"),"Incomplete calibration checkpoint")
          counts["resumed"] <- counts["resumed"]+1L
        } else {
          # Detect hot edits before generating each new calibration dataset.
          codex_assert(identical(spec,new_tx_calibration_spec(spec$module_path,spec$entry_path,
            spec$protocol_path,spec$mode)),"Calibration source/configuration was changed during the run")
          started <- codex_time_utc(); elapsed <- proc.time()
          warnings <- character(); data_hash <- NULL
          answer <- tryCatch(withCallingHandlers({
            data <- new_m17_generate(cfg,seed)
            data_hash <- digest::digest(list(y=data$y,X=data$X,truth=data$truth),algo="sha256")
            set.seed(as.integer(100000000L+seed))
            fit <- new_tx_calibration_trial(data,c_grid)
            list(status="complete",fit=fit)
          },warning=function(w) {
            warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
          }),error=function(e)list(status="failed",error=conditionMessage(e)))
          timing <- proc.time()-elapsed
          record <- c(list(identity=identity,configuration=cfg,data_sha256=data_hash,
            algorithm_seed=as.integer(100000000L+seed),warnings=warnings,
            started_utc=started,finished_utc=codex_time_utc(),
            elapsed_seconds=unname(timing["elapsed"]),
            cpu_seconds=unname(sum(timing[c("user.self","sys.self")]))),answer)
          codex_write_record(path,record)
          codex_assert(identical(codex_read_record(path),record),"Calibration checkpoint readback mismatch")
          counts["computed"] <- counts["computed"]+1L
        }
        if(record$status=="complete") {
          fit <- record$fit
          codex_assert(identical(fit$c_grid,c_grid)&&length(fit$loss)==length(c_grid)&&
            all(is.finite(fit$loss))&&fit$chosen==which.min(fit$loss)&&
            fit$c==c_grid[fit$chosen]&&fit$T_reference==cfg$T&&
            identical(fit$boundary,fit$chosen%in%c(1L,length(c_grid))),
            "Saved calibration grid, loss or selection mismatch")
          codex_assert(is.character(record$data_sha256)&&nchar(record$data_sha256)==64L&&
            record$algorithm_seed==100000000L+seed,"Saved calibration seed/data hash missing")
          chosen[replication] <- fit$chosen
        } else counts["failed"] <- counts["failed"]+1L
        if(replication%%10L==0L||replication==spec$replications) {
          cat("Major17 calibration",spec$mode,"round",round_index,cfg$id,replication,"/",
            spec$replications,"; explicit failures so far",counts["failed"],"\n"); flush.console()
        }
      }
      choices[[cfg$id]] <- chosen
    }
    decision <- new_tx_calibration_round_decision(choices,exponent_grid,round_index,
      spec$replications,spec$boundary_count,spec$max_expansions)
    decision$calibration_signature <- signature; decision$round_signature <- round_signature
    decision$mode <- spec$mode; decision$choices <- choices
    decision_path <- file.path(round_directory,"decision.rds")
    if(file.exists(decision_path)) codex_assert(identical(codex_read_record(decision_path),decision),
      "Calibration saved round decision differs") else codex_write_record(decision_path,decision)
    if(decision$status!="expand_grid") break
    exponent_grid <- decision$next_exponent_grid
  }
  # Never emit a performance-ready c file here. Independent acceptance is separate.
  list(status=decision$status,mode=spec$mode,directory=normalizePath(directory,winslash="/"),
    counts=counts,decision=decision,signature=signature,frozen_for_performance=FALSE)
}
