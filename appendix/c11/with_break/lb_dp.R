# Isolated Leonardi--Buhlmann (2016) equation-based implementation.
# Sourcing defines functions only. No production input, old engine, or truth is read.

lb_protocol <- function() list(
  version="LB2016_section5_fixed_grid_v1", paper="https://arxiv.org/html/1601.03704v1",
  delta=.1, lambda_grid=c((1+10*(0:199))/1000,2), k_grid=1:10,
  training="odd observations", validation="even observations",
  mapping="odd row 2i-1 and even row 2i share compressed-time segment i",
  loss="segment RSS/N + lambda*sqrt(m/N)*sum(abs(beta))",
  outer_loss="sum of fitted segment RSS/N, fixed k; no L1 term in outer DP",
  glmnet_lambda="lambda*sqrt(N/m)/2", intercept=FALSE, standardize=FALSE,
  cv_loss="sum of all held-out squared errors, observation weighted",
  cv_ties="exact minimum SSE; fewer segments, then larger lambda",
  partition_ties="exact training-RSS tie: earliest last segment start, recursively",
  dp_execution="exact_complete_partition_feasibility_v3",
  final="same selected numerical lambda, full-sample global fixed-k DP; retain Lasso beta",
  numerical=list(glmnet_thresh=1e-8,kkt_tolerance=1e-8,max_sweeps=100000L,
                 solver_version="same_objective_fast_initialization_v5"),
  supplements="Grid density, pair mapping, ties, and final refit are frozen implementation choices; not author software or exact author-code replication.")

lb_compile <- function(directory=".",cache_directory=file.path(directory,"build")) {
  stopifnot(requireNamespace("glmnet",quietly=TRUE),requireNamespace("Rcpp",quietly=TRUE),
            requireNamespace("RcppArmadillo",quietly=TRUE))
  Rcpp::sourceCpp(file.path(directory,"lb_dp.cpp"),cacheDir=cache_directory,
                  rebuild=FALSE,showOutput=FALSE,env=environment(lb_compile))
  invisible(TRUE)
}

lb_assert_data <- function(y,X) {
  stopifnot(is.numeric(y),is.matrix(X),is.numeric(X),length(y)==nrow(X),
            ncol(X)>=1L,length(y)>=1L,all(is.finite(y)),all(is.finite(X)))
}

lb_lasso_path <- function(y,X,lambda,N=length(y),kkt_tolerance=1e-8) {
  lb_assert_data(y,X); m<-length(y); p<-ncol(X)
  stopifnot(N>=m,length(N)==1L,length(lambda)>=1L,all(is.finite(lambda)),
            all(lambda>0),!anyDuplicated(lambda),kkt_tolerance>0)
  order_lambda<-order(lambda,decreasing=TRUE); descending<-lambda[order_lambda]
  B<-matrix(0,p,length(lambda)); fallback<-0L; solver_error<-NULL
  if(any(y!=0) && any(X!=0)) {
    # glmnet requires >=2 columns. A dummy zero column cannot affect the objective.
    Z<-if(p==1L)cbind(X,0)else X
    g<-tryCatch(glmnet::glmnet(Z,y,alpha=1,lambda=descending*sqrt(N/m)/2,
      standardize=FALSE,intercept=FALSE,thresh=1e-8,maxit=10000000L),error=identity)
    usable<-!inherits(g,"error") && g$jerr==0L && ncol(g$beta)==length(lambda)
    if(usable) {
      stopifnot(max(abs(g$lambda-descending*sqrt(N/m)/2))<1e-12)
      B[,order_lambda]<-as.matrix(g$beta)[seq_len(p),,drop=FALSE]
    } else solver_error<-if(inherits(g,"error"))conditionMessage(g)else"glmnet incomplete path or nonzero jerr"
  }
  audit<-lb_audit_cpp(y,X,B,lambda,as.integer(N),kkt_tolerance)
  bad<-which(as.numeric(audit$kkt)>as.numeric(audit$bound))
  for(j in order_lambda[order_lambda%in%bad]) {
    q<-lb_polish_cpp(y,X,B[,j],lambda[j],as.integer(N),kkt_tolerance,100000L)
    B[,j]<-q$beta; fallback<-fallback+1L
  }
  if(length(bad))audit<-lb_audit_cpp(y,X,B,lambda,as.integer(N),kkt_tolerance)
  stopifnot(all(is.finite(B)),all(audit$kkt<=audit$bound),all(is.finite(audit$rss)))
  list(beta=B,rss=as.numeric(audit$rss),kkt=as.numeric(audit$kkt),
       kkt_bound=as.numeric(audit$bound),penalty=as.numeric(audit$penalty),
       objective=as.numeric(audit$rss)/N+lambda*sqrt(m/N)*colSums(abs(B)),
       fallback_count=fallback,solver_error=solver_error)
}

# Exact feasibility, independent of X, y, lambda, validation, or fitted outcomes.
lb_feasible_intervals <- function(n,minimum,target_k) {
  stopifnot(n>=minimum,minimum>=1,all(target_k>=1),all(target_k*minimum<=n))
  eligible<-matrix(FALSE,n,n)
  for(e in seq.int(minimum,n)) {
    s<-seq_len(e-minimum+1L);left<-s-1L;right<-n-e
    amin<-as.integer(left>0L);amax<-left%/%minimum
    bmin<-as.integer(right>0L);bmax<-right%/%minimum
    side_valid<-(left==0L|left>=minimum)&(right==0L|right>=minimum)
    allowed<-rep(FALSE,length(s))
    for(k in target_k)allowed<-allowed|((k-1L>=amin+bmin)&(k-1L<=amax+bmax))
    eligible[s,e]<-side_valid&allowed
  }
  eligible
}

# Stream all intervals usable in a complete requested-k partition. No outcome pruning.
lb_interval_dp <- function(y,X,lambda,minimum,K,validation_y=NULL,validation_X=NULL,
                           progress=NULL,kkt_tolerance=1e-8,target_k=seq_len(K),prune=TRUE) {
  lb_assert_data(y,X); n<-length(y); L<-length(lambda)
  stopifnot(minimum>=1,minimum==as.integer(minimum),K>=1,K==as.integer(K),K*minimum<=n)
  stopifnot(length(target_k)>=1L,all(target_k%in%seq_len(K)),!anyDuplicated(target_k))
  has_validation<-!is.null(validation_y)
  if(has_validation) {
    lb_assert_data(validation_y,validation_X)
    stopifnot(length(validation_y)==n,ncol(validation_X)==ncol(X))
  } else stopifnot(is.null(validation_X))
  state<-lb_state_create_cpp(n,as.integer(K),L,as.integer(minimum))
  eligible<-lb_feasible_intervals(n,minimum,target_k)
  count<-0L; fallback<-0L; max_kkt_ratio<-0; start<-proc.time()[[3L]]
  for(e in seq.int(minimum,n)) {
    starts<-if(prune)which(eligible[,e])else seq_len(e-minimum+1L)
    for(s in starts) {
      ix<-seq.int(s,e)
      fit<-lb_lasso_path(y[ix],X[ix,,drop=FALSE],lambda,N=n,kkt_tolerance=kkt_tolerance)
      val<-if(has_validation)colSums((validation_y[ix]-validation_X[ix,,drop=FALSE]%*%fit$beta)^2)else rep(0,L)
      lb_state_update_cpp(state,s,e,fit$rss/n,val)
      count<-count+1L; fallback<-fallback+fit$fallback_count
      max_kkt_ratio<-max(max_kkt_ratio,fit$kkt/fit$kkt_bound)
    }
    if(!is.null(progress))progress(list(endpoint=e,n=n,intervals=count,seconds=proc.time()[[3L]]-start))
  }
  out<-lb_state_finish_cpp(state)
  stopifnot(all(is.finite(out$rss[target_k,,drop=FALSE])))
  out$lambda<-lambda; out$minimum<-minimum; out$K<-K; out$n<-n
  out$target_k<-as.integer(target_k)
  out$diagnostics<-list(intervals=count,lasso_solutions=count*L,
    complete_partition_eligible=sum(eligible),pruned=isTRUE(prune),
    fallback_count=fallback,max_kkt_ratio=max_kkt_ratio,seconds=proc.time()[[3L]]-start)
  out
}

lb_partition <- function(dp,k,lambda_index) {
  stopifnot(k>=1L,k<=dp$K,lambda_index>=1L,lambda_index<=length(dp$lambda))
  stopifnot(k%in%dp$target_k)
  ends<-dp$ends[[k+dp$K*(lambda_index-1L)]]
  starts<-c(1L,head(ends,-1L)+1L)
  list(starts=as.integer(starts),ends=as.integer(ends),breaks=as.integer(starts[-1L]),
       k=as.integer(k),lambda=dp$lambda[lambda_index],rss_over_N=dp$rss[k,lambda_index],
       validation_sse=dp$validation_sse[k,lambda_index])
}

lb_select <- function(dp,k_grid=seq_len(dp$K)) {
  stopifnot(all(k_grid%in%dp$target_k))
  grid<-expand.grid(k=as.integer(k_grid),lambda_index=seq_along(dp$lambda))
  grid$lambda<-dp$lambda[grid$lambda_index]
  grid$validation_sse<-dp$validation_sse[cbind(grid$k,grid$lambda_index)]
  pick<-order(grid$validation_sse,grid$k,-grid$lambda,method="radix")[1L]
  list(k=grid$k[pick],lambda=grid$lambda[pick],lambda_index=grid$lambda_index[pick],
       validation_sse=grid$validation_sse[pick],candidates=grid)
}

lb_cv <- function(y,X,protocol=lb_protocol(),progress=NULL) {
  lb_assert_data(y,X); n<-length(y)
  stopifnot(n%%2L==0L)
  train<-seq.int(1L,n,by=2L); validation<-train+1L; N<-length(train)
  minimum<-ceiling(protocol$delta*N); K<-max(protocol$k_grid)
  dp<-lb_interval_dp(y[train],X[train,,drop=FALSE],protocol$lambda_grid,minimum,K,
    y[validation],X[validation,,drop=FALSE],progress,
    kkt_tolerance=protocol$numerical$kkt_tolerance)
  list(selected=lb_select(dp,protocol$k_grid),dp=dp,train=train,validation=validation,
       training_n=N,minimum=minimum,protocol=protocol)
}

lb_fit <- function(y,X,protocol=lb_protocol(),progress=NULL) {
  cv<-lb_cv(y,X,protocol,progress); chosen<-cv$selected; n<-length(y)
  dp<-lb_interval_dp(y,X,chosen$lambda,ceiling(protocol$delta*n),chosen$k,
    progress=progress,kkt_tolerance=protocol$numerical$kkt_tolerance,target_k=chosen$k)
  part<-lb_partition(dp,chosen$k,1L); path<-matrix(0,n,ncol(X)); fits<-vector("list",chosen$k)
  for(j in seq_len(chosen$k)) {
    ix<-seq.int(part$starts[j],part$ends[j])
    q<-lb_lasso_path(y[ix],X[ix,,drop=FALSE],chosen$lambda,N=n,
                     kkt_tolerance=protocol$numerical$kkt_tolerance)
    path[ix,]<-matrix(q$beta[,1L],length(ix),ncol(X),byrow=TRUE); fits[[j]]<-q
  }
  # Recomputed coefficients must reproduce the fixed-k objective to numerical tolerance.
  actual<-sum(vapply(fits,function(q)q$rss,numeric(1)))/n
  stopifnot(abs(actual-part$rss_over_N)<=1e-8*max(1,abs(actual)))
  list(path=path,intercepts=rep(0,n),breaks=part$breaks,partition=part,fits=fits,
       cv=cv,final_diagnostics=dp$diagnostics,protocol=protocol,
       boundary=chosen$lambda%in%range(protocol$lambda_grid) || chosen$k%in%range(protocol$k_grid),
       breakpoint_convention="first observation of new segment")
}
