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
