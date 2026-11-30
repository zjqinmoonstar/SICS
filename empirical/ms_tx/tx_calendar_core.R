# TX author-GFRS/AGL, with explicitly documented adapter and executable-boundary repairs.
# eps=2.5*p/n and final ALasso are SICS adaptation, not recovered author empirical driver.
# BA is not invoked: no empirical driver or cluster_e was supplied; paper's main stages are GFRS/AGL/ALasso.
tx_design <- function(x,points,intercept=INTERCEPT) {
 n<-nrow(x);points<-as.integer(points);stopifnot(length(points)>=1,points[1]==1,all(points>=1&points<=n))
 out<-do.call(cbind,lapply(points,function(b){z<-x;if(b>1)z[seq_len(b-1L),]<-0;z}))
 if(intercept)cbind(1,out)else out
}
tx_projection_rss <- function(y,design) {
 # Algebraically the original y'(I-D ginv(D'D)D')y, without constructing n-by-n projection.
 xy<-crossprod(design,y);rss<-as.numeric(crossprod(y)-crossprod(xy,MASS::ginv(crossprod(design))%*%xy))
 if(!is.finite(rss)||rss<=0)stop('TX_nonpositive_projection_RSS')
 rss
}
tx_ebic <- function(sigma,size,n,p)n*log(sigma)+size*p*log(n) # author eta=0

tx_initial_candidates <- function(n,radius) {
 j<-seq_len(n);j[abs(j-1L)>radius & abs(j-n)>radius]
}

tx_screen <- function(x,y,epsilon=2.5*ncol(x)/nrow(x)) {
 n<-nrow(x);p<-ncol(x);radius<-n*epsilon
 points<-1L;design<-tx_design(x,points);rss<-tx_projection_rss(y,design)/n
 ebic<-tx_ebic(rss,1L,n,p);trace<-list(list(step=1L,point=1L,sigma=rss,ebic=ebic,candidates=0L,accepted=TRUE))
 candidates<-tx_initial_candidates(n,radius);stop_reason<-if(length(candidates))'no_remaining_candidates' else 'no_initial_candidates'
 # Paper p5 excludes epsilon neighborhoods of both endpoints 1 and T.
 # User-approved first-strict-increase stopping below. Author supplied function was single-ended.
 while(length(candidates)>0&&length(points)<=n/p) {
  values<-vapply(candidates,function(b)tx_projection_rss(y,cbind(design,tx_design(x,c(1L,b),FALSE)[,(p+1):(2*p),drop=FALSE]))/n,numeric(1))
  chosen<-candidates[which.min(values)];value<-min(values)
  trial_ebic<-tx_ebic(value,length(points)+1L,n,p)
  accepted<-trial_ebic<=tail(ebic,1L) # Equal eBIC is retained; only a strict increase rejects.
  trace[[length(trace)+1L]]<-list(step=length(points)+1L,point=chosen,sigma=value,ebic=trial_ebic,candidates=length(candidates),accepted=accepted)
  if(!accepted){stop_reason<-'first_strict_ebic_increase_candidate_removed';break}
  points<-c(points,chosen);design<-tx_design(x,points);ebic<-c(ebic,trial_ebic)
  # Repair author ':' half-integer bug: exactly the intended distance neighborhood.
  candidates<-candidates[abs(candidates-chosen)>radius]
  if(length(candidates)>0&&length(points)>n/p)stop_reason<-'author_group_count_limit'
 }
 list(points=points,trace=trace,epsilon=epsilon,radius=radius,stop_reason=stop_reason,
      initial_candidate_count=length(tx_initial_candidates(n,radius)),candidate_rule='paper_both_endpoints_strict_distance',
      stopping_rule='user_first_strict_increase_remove_and_stop_equal_retained')
}

tx_groups_to_breaks <- function(beta,index,p) {
 stopifnot(length(beta)==length(index)*p)
 active<-vapply(seq_along(index),function(k)any(beta[((k-1L)*p+1L):(k*p)]!=0),logical(1))
 # Do not assume the first active group is the baseline: all real active jump groups count.
 sort(unique(c(1L,index[active&index!=1L])))
}
tx_agl <- function(x,y,index) {
 n<-nrow(x);p<-ncol(x);index<-as.integer(index)
 if(length(index)==1L)return(list(breaks=1L,index=index,stage='one_baseline_group',lambda=numeric(),gbic=numeric()))
 full<-tx_design(x,index);coef<-as.vector(MASS::ginv(crossprod(full))%*%crossprod(full,y));if(INTERCEPT)coef<-coef[-1]
 xx<-if(INTERCEPT)full[,-1,drop=FALSE]else full
 weight<-vapply(seq_along(index),function(i)1/sqrt(sum(coef[((i-1)*p+1):(i*p)]^2)),numeric(1))
 if(any(!is.finite(weight)))stop('TX_AGL_nonfinite_author_adaptive_weight')
 group<-rep(seq_along(index),each=p)
 fit1<-gglasso::gglasso(x=xx,y=y,group=group,pf=weight,loss='ls',intercept=INTERCEPT)
 lambda_max<-fit1$lambda[which(fit1$df==0)]
 if(!length(lambda_max)||any(!is.finite(lambda_max))||any(lambda_max<=0))stop('TX_AGL_no_zero_group_lambda')
 lambda<-exp(runif(50,min=log(.0001*lambda_max),max=log(lambda_max)))
 fit2<-gglasso::gglasso(x=xx,y=y,lambda=lambda,group=group,pf=weight,loss='ls',intercept=INTERCEPT)
 if(ncol(fit2$beta)!=50L)stop('TX_AGL_incomplete_lambda_path')
 bps<-lapply(seq_len(ncol(fit2$beta)),function(i)tx_groups_to_breaks(fit2$beta[,i],index,p))
 gbic<-vapply(bps,function(b){ds<-tx_design(x,b);log(tx_projection_rss(y,ds)/n)+log(n)*ncol(ds)/n},numeric(1))
 best<-which.min(gbic)
 list(breaks=bps[[best]],index=index,stage='author_AGL_adapted',lambda=fit2$lambda,chosen_lambda=fit2$lambda[best],gbic=gbic,chosen=best,weights=weight)
}

tx_latest_regime <- function(pair,breaks,min_months=40L) {
 starts<-sort(unique(c(1L,as.integer(breaks))));stopifnot(all(starts>=1L&starts<=nrow(pair$x)))
 b<-tail(starts,1L);span<-pair$train_response_cutoff_month-pair$y_month[b]+1L
 list(start=b,break_date=pair$y_dates[b],calendar_months=span,rows=nrow(pair$x)-b+1L,
      eligible=span>=min_months,starts=starts,indices=seq.int(b,nrow(pair$x)))
}
load_submitted_alasso <- function(path) {
 e<-new.env(parent=globalenv());ff<-parse(path)
 for(z in ff)if(is.call(z)&&length(z)==3L&&as.character(z[[1]])%in%c('<-','=')&&is.call(z[[3]])&&identical(z[[3]][[1]],as.name('function')))eval(z,e)
 e
}
run_tx <- function(pair,seed,original_functions) {
 if(pair$test_missing)return(list(status='unavailable_test_feature',reason='Original complete-case feature month is absent; no calendar compression or imputation.',test_feature=pair$test_feature))
 RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(seed)
 epsilon<-2.5*ncol(pair$x)/nrow(pair$x)
 if(epsilon>0.5){
  # Explicit user-approved sufficient condition: do not execute either GFRS or AGL.
  screen<-list(points=1L,trace=list(),epsilon=epsilon,radius=nrow(pair$x)*epsilon,
    initial_candidate_count=0L,stop_reason='user_epsilon_strictly_above_half_skip_GFRS_AGL',
    candidate_rule='paper_both_endpoints_strict_distance',stopping_rule='user_first_strict_increase_remove_and_stop_equal_retained',fastpath=TRUE)
  agl<-list(breaks=1L,index=1L,stage='epsilon_fastpath_AGL_not_called',lambda=numeric(),gbic=numeric())
 }else{screen<-tx_screen(pair$x,pair$y,epsilon);agl<-tx_agl(pair$x,pair$y,screen$points)}
 regime<-tx_latest_regime(pair,agl$breaks)
 details<-list(method='TX',seed=seed,screen=screen,agl=agl,regime=regime)
 if(!regime$eligible)return(c(list(status='infeasible_recent_regime_under_40_calendar_months'),details))
 ix<-regime$indices;x<-pair$x[ix,,drop=FALSE];y<-pair$y[ix]
 # Exact SICS ALasso convention: centered generalized-inverse weights, gamma=2,
 # intercept=FALSE standardize=TRUE glmnet, random 5-fold lambda.min. Full-regime weights, not fold-local.
 selcoef<-arm_alasso(x,y);support<-which(selcoef[-1]!=0)
 fit<-post_ols(x,y,pair$xp,support)
 c(list(status='computed',support_names=pair$dictionary[support],selection_coef=selcoef),details,fit)
}

arm_alasso<-function(x,y) {
 if(INTERCEPT){xc<-sweep(x,2,colMeans(x),'-');yc<-y-mean(y)}else{xc<-x;yc<-y}
 ols_coef<-as.vector(MASS::ginv(crossprod(xc))%*%crossprod(xc,yc))
 fit<-glmnet::cv.glmnet(x,y,penalty.factor=1/abs(ols_coef)^2,intercept=INTERCEPT,nfolds=5)
 as.vector(coef(fit,s='lambda.min'))
}
