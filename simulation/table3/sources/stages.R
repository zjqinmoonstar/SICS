# Round42: original estimators; user-authorized staged truncation and CV selection.
source('../autodl_workbench27_neg08firstcv_v38/common.R')
root42<-'../iterations/rmse_iter42_tieM_v14'
atomic42<-function(path,x){tmp<-paste0(path,'.',Sys.getpid(),'.tmp');saveRDS(list(payload=x,sha256=digest(x,algo='sha256')),tmp);stopifnot(!file.exists(path));stopifnot(file.rename(tmp,path))}
read42<-function(path){z<-readRDS(path);stopifnot(identical(z$sha256,digest(z$payload,algo='sha256')));z$payload}
folds42<-function(n)lapply(1:5,function(k){v<-which((seq_len(n)-1L)%%5L==k-1L);list(train=setdiff(seq_len(n),v),validation=v)})
stability42<-function(y,X,ds,block_width=1L,split_id=1L){
 n<-length(y);p<-ncol(X);a<-which(((seq_len(n)-1L)%/%block_width)%%2L==0L);b<-setdiff(seq_len(n),a)
 if(split_id>6L){set.seed(420000L+as.integer(split_id));a<-sort(sample.int(n,floor(n/2)));b<-setdiff(seq_len(n),a)}
 stopifnot(min(length(a),length(b))>p,all(ds>=1L & ds<p))
 pairs<-lapply(ds,function(d)list(new_sics(y[a],X[a,,drop=FALSE],d)$selected,new_sics(y[b],X[b,,drop=FALSE],d)$selected))
 score<-vapply(seq_along(ds),function(i){d<-ds[i];(length(intersect(pairs[[i]][[1]],pairs[[i]][[2]]))-d^2/p)/(d-d^2/p)},numeric(1))
 j<-order(-score,-ds)[1L]
 list(d=ds[j],candidates=ds,stability=score,selected_index=j,sets=pairs,folds=list(a,b),block_width=block_width,criterion='two complementary block halves;chance-adjusted overlap;maximum score,exact ties larger d in fixed non-full domain;no truth/no OLS')
}
prefix42<-function(y,X,theta,cache=NULL){
 n<-length(y);s<-acc_memo(cache,paste0('screen:',theta$d),function()new_sics(y,X,theta$d));z<-X[,s$selected,drop=FALSE]
 scan<-acc_memo(cache,paste('scan',theta$d,theta$h,sep=':'),function()lrs_candidates(y,z,theta$h,1L));if(!scan$ok)stop(scan$reason)
 b<-lrs_select_scores(scan$centers,scan$scores,theta$h,theta$M);if(!b$ok)stop(b$reason)
 screen<-s$selected
 rss<-function(lo,hi)acc_memo(cache,paste('prefix_rss',theta$d,lo,hi,sep=':'),function()new_ols(y[lo:hi],X[lo:hi,screen,drop=FALSE])$rss)
 obj<-function(bp){pt<-c(1L,sort(bp),n+1L);sum(vapply(seq_len(length(pt)-1L),function(k)rss(pt[k],pt[k+1L]-1L),numeric(1)))+length(bp)*theta$a1*n^theta$beta1}
 bp<-acc_memo(cache,paste('prefix_bp',theta$d,theta$h,theta$M,sprintf('%a',theta$a1*n^theta$beta1),sep=':'),function()new_delete(b$breaks,obj))
 pt<-c(1L,bp$kept,n+1L);regimes<-lapply(seq_len(length(pt)-1L),function(k)list(selected=screen,fit=new_ols(y[pt[k]:(pt[k+1L]-1L)],X[pt[k]:(pt[k+1L]-1L),screen,drop=FALSE])))
 list(breaks=bp$kept,break_path=bp$path,regimes=regimes,screen=screen,preliminary=b$breaks,scale=1,actual=list(n=n,d=theta$d,h=theta$h,M=theta$M,omega1=theta$a1*n^theta$beta1))
}
domains42<-function(grid,n,p,d,folds=NULL){
 fs<-if(is.null(folds))folds42(n)else folds;sz<-c(n,vapply(fs,function(f)length(f$train),integer(1)))
 domains<-lapply(sz,function(nn){g<-acc_parameters(grid,nn,p);g$d<-as.integer(d);g$legal<-g$h>g$d+1L & nn-2*g$h+1 >=(g$M-1)*(2*g$h-1)+1;g})
 keep<-Reduce('&',lapply(domains,function(g)g$legal));domains<-lapply(domains,function(g)g[keep,,drop=FALSE]);grid<-grid[keep,,drop=FALSE]
 if(!nrow(grid))stop('NO_LEGAL_CANDIDATES_FIXED_D')
 sig<-do.call(paste,c(lapply(domains,function(g)paste(g$d,g$h,g$M,sprintf('%a',g$omega1),sprintf('%a',g$a2),sep=':')),sep='|'));ix<-!duplicated(sig)
 list(grid=grid[ix,,drop=FALSE],domains=lapply(domains,function(g)g[ix,,drop=FALSE]),folds=fs)
}
cv42<-function(y,X,grid,d,stage,cores=5L){
 plan<-domains42(grid,length(y),ncol(X),d);J<-nrow(plan$grid)
 runfold<-function(k){f<-plan$folds[[k]];cache<-new.env(parent=emptyenv());loss<-rep(Inf,J);err<-rep('',J);stats<-vector('list',J)
  for(j in seq_len(J)){tryCatch({t<-plan$domains[[k+1L]][j,];fit<-if(stage==2L)prefix42(y[f$train],X[f$train,,drop=FALSE],t,cache)else acc_fit(y[f$train],X[f$train,,drop=FALSE],t,cache)
   sq<-(y[f$validation]-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation))^2;part<-bc_fold(fit,sq,f$train,f$validation);if(!is.finite(part$loss))stop('nonfinite_fold_loss');loss[j]<-part$loss;stats[[j]]<-part
  },error=function(e){err[j]<<-conditionMessage(e)})}
  list(loss=loss,errors=err,statistics=stats)}
 ans<-parallel::mclapply(1:5,runfold,mc.cores=cores,mc.set.seed=FALSE);stopifnot(!any(vapply(ans,inherits,logical(1),'try-error')))
 loss<-do.call(cbind,lapply(ans,'[[','loss'));eligible<-which(rowSums(is.finite(loss))==5L);if(!length(eligible))stop('ALL_CV_CANDIDATES_INVALID')
 mx<-apply(loss[eligible,,drop=FALSE],1,max);score<-rep(0,length(mx));nz<-mx>0;score[nz]<-mx[nz]*sqrt(rowMeans((loss[eligible[nz],,drop=FALSE]/mx[nz])^2));j<-eligible[order(score,rowMeans(loss[eligible,,drop=FALSE]),eligible)[1L]]
 list(theta=plan$domains[[1]][j,],selected_row=plan$grid[j,],selected_index=j,fold_loss=loss,fold_details=ans,eligible=eligible,scores=score,plan=plan,criterion='fixed-d original balanced heldout MSE;RMS across all5 folds,mean/index ties;stage2 prefix,stage3 full original estimator')
}
source('../iterations/rmse_iter42_tieM_v14/effective_cv.R')
job42<-function(spec,cores=4L){
 cfg<-spec$configuration;stage<-spec$stage;stopifnot(identical(spec$dgp,'dgp05'));first<-wb_data('replication',cfg,'dgp05');stopifnot(first$configuration$T==spec$T)
 prior<-if(stage==2L&&!is.null(spec$evaluation_source))load_verified42(spec$evaluation_source,spec$evaluation_source_sha)else NULL
 cached_cv<-if(stage==2L&&!is.null(spec$cv_source))load_verified42(spec$cv_source,spec$cv_source_sha)$cv else NULL
 cv<-tryCatch(if(stage==1L)stability42(first$y,first$X,as.integer(unlist(spec$ds)),as.integer(spec$block_width),as.integer(spec$split_id))else if(stage==2L)cv_break42(first$y,first$X,read.csv(spec$grid,stringsAsFactors=FALSE),spec$d,cores=min(5L,cores),previous=cached_cv,block_width=spec$cv_block_width)else cv42(first$y,first$X,read.csv(spec$grid,stringsAsFactors=FALSE),spec$d,stage,cores=min(5L,cores)),error=function(e)list(failed=TRUE,error=conditionMessage(e)))
 if(isTRUE(cv$failed)){
  draws<-lapply(1:100,function(rep){idx<-(rep-1L)*27L+cfg;dat<-wb_data('replication',idx,'dgp05');list(replicate=rep,index=idx,seed=dat$seed,data_sha=digest(dat,algo='sha256'),answer=list(ok=FALSE,error=paste('CV_FAILED',cv$error),metric=list(status='failed',PCE=0L)))})
  return(list(spec=spec,parameter=list(d=if(stage==1L)max(unlist(spec$ds))else spec$d),cv=cv,draws=draws,original_source_hashes=wb_hashes(),N=100))
 }
 param<-if(stage==1L)list(d=cv$d)else cv$theta
 one<-function(rep){idx<-(rep-1L)*27L+cfg;dat<-wb_data('replication',idx,'dgp05')
  val<-tryCatch({if(stage==1L){s<-new_sics(dat$y,dat$X,param$d);list(ok=TRUE,screen=s$selected,metric=list(status='complete',CR=length(intersect(s$selected,dat$support))/length(dat$support),screen_full=all(dat$support%in%s$selected),missing=length(setdiff(dat$support,s$selected))))}else{
   fit<-if(stage==2L)prefix42(dat$y,dat$X,param,new.env(parent=emptyenv()))else acc_fit(dat$y,dat$X,param,new.env(parent=emptyenv()));arm<-list(ok=TRUE,fit=fit,theta=param);mt<-acc_metrics(arm,dat);if(stage==2L){mt$coefficient_rmse<-NA_real_;mt$coefficient_sse<-NA_real_;mt$metric_version<-'IC1_prefix_CR_PCE_HD_only'};list(ok=TRUE,fit=fit,metric=mt)}
  },error=function(e)list(ok=FALSE,error=conditionMessage(e),metric=list(status='failed',PCE=0L)))
  list(replicate=rep,index=idx,seed=dat$seed,data_sha=digest(dat,algo='sha256'),answer=val)}
 reused<-!is.null(prior)&&prior$spec$stage==2L&&identical(prior$spec$dgp,spec$dgp)&&prior$spec$configuration==cfg&&identical(full_signature(prior$parameter),full_signature(param))&&all(vapply(prior$draws,function(z)isTRUE(z$answer$ok),logical(1)))
 draws<-if(reused)prior$draws else parallel::mclapply(1:100,one,mc.cores=cores,mc.set.seed=FALSE);stopifnot(!any(vapply(draws,inherits,logical(1),'try-error')))
 list(spec=spec,parameter=param,cv=cv,draws=draws,original_source_hashes=wb_hashes(),N=100,new_evaluations=if(reused)0L else 100L,reused_evaluations=if(reused)100L else 0L,reuse_source=if(reused)list(path=spec$evaluation_source,sha=spec$evaluation_source_sha)else NULL)
}
summary42<-function(x){
 valid<-Filter(function(z)isTRUE(z$answer$ok),x$draws);ms<-lapply(valid,function(z)z$answer$metric);N<-length(x$draws);stage<-x$spec$stage
 cr<-if(length(ms))100*mean(vapply(ms,'[[',numeric(1),'CR'))else NA_real_
 pce<-if(stage>=2L)100*sum(vapply(ms,'[[',numeric(1),'PCE'))/N else NA_real_
 hd<-if(stage>=2L && length(ms))vapply(ms,'[[',numeric(1),'HD100')else numeric()
 rmse<-if(stage==3L && length(ms))vapply(ms,'[[',numeric(1),'coefficient_rmse')else numeric();rmse<-rmse[!is.na(rmse)]
 list(configuration=x$spec$configuration,T=x$spec$T,jp=x$spec$jp,DGP=x$spec$DGP,stage=stage,round=x$spec$round,N=N,success=length(valid),failed=N-length(valid),CR=cr,CR_all100=length(valid)==100L&&all(vapply(ms,function(m)isTRUE(m$screen_full),logical(1))),PCE=pce,HD100=if(length(hd))mean(hd)else NA_real_,InfHD=sum(is.infinite(hd)),RMSE=if(length(rmse))mean(rmse)else NA_real_,rmse_denominator=length(rmse),new_evaluations=if(is.null(x$new_evaluations))N else min(N,x$new_evaluations),reused_evaluations=if(is.null(x$reused_evaluations))0L else min(N,x$reused_evaluations),new_CV_candidates=x$cv$new_candidates,reused_CV_candidates=x$cv$reused_candidates,effective_domain_sha=if(stage==2L&&!isTRUE(x$cv$failed))digest(sort(effective_signature(x$cv$plan)),algo='sha256')else NULL,d=x$parameter$d,parameter=x$parameter,selected_row=if(stage>=2L)x$cv$selected_row else NULL)
}
audit42<-function(x){
 stopifnot(x$N==100,length(x$draws)==100,identical(x$original_source_hashes,wb_hashes()))
 if(isTRUE(x$reused_evaluations==100L)){prior<-load_verified42(x$reuse_source$path,x$reuse_source$sha);stopifnot(identical(x$draws,prior$draws),identical(full_signature(x$parameter),full_signature(prior$parameter)),x$spec$configuration==prior$spec$configuration,identical(x$spec$dgp,prior$spec$dgp))}
 cfg<-x$spec$configuration;stage<-x$spec$stage
 first<-wb_data('replication',cfg,'dgp05')
 if(isTRUE(x$cv$failed))stopifnot(all(vapply(x$draws,function(z)!isTRUE(z$answer$ok),logical(1))))
 else if(stage==1L)stopifnot(identical(x$cv,stability42(first$y,first$X,as.integer(unlist(x$spec$ds)),as.integer(x$spec$block_width),as.integer(x$spec$split_id))))
 else{
  L<-x$cv$fold_loss;if(stage==2L){stopifnot(identical(x$cv$plan$folds,block_folds42(length(first$y),x$spec$cv_block_width)));audit_break_choice(x$cv);pick<-x$cv$selected_index}else{ok<-which(rowSums(is.finite(L))==5L);scores<-vapply(ok,function(i){v<-L[i,];m<-max(v);if(m==0)0 else sqrt(sum((v/m)^2)/5)*m},numeric(1));pick<-ok[order(scores,rowMeans(L[ok,,drop=FALSE]),ok)[1L]]};stopifnot(pick==x$cv$selected_index,identical(x$parameter,x$cv$plan$domains[[1]][pick,]))
  for(k in 1:5){f<-x$cv$plan$folds[[k]];theta<-x$cv$plan$domains[[k+1]][pick,];fit<-if(stage==2L)prefix42(first$y[f$train],first$X[f$train,,drop=FALSE],theta,NULL)else acc_fit(first$y[f$train],first$X[f$train,,drop=FALSE],theta,NULL);squared<-(first$y[f$validation]-acc_predict(fit,first$X[f$validation,,drop=FALSE],f$train,f$validation))^2;v<-if(stage==2L)sum(squared)/length(squared)else bc_fold(fit,squared,f$train,f$validation)$loss;stopifnot(isTRUE(all.equal(v,L[pick,k],tolerance=1e-12)));if(stage==2L)stopifnot(identical(as.numeric(f$train[fit$breaks])/length(first$y),x$cv$fold_details[[k]]$breaks[[pick]]))}
 }
 for(z in x$draws){dat<-wb_data('replication',z$index,'dgp05');stopifnot(z$seed==dat$seed,z$data_sha==digest(dat,algo='sha256'));a<-z$answer
  if(isTRUE(a$ok)){
   if(stage==1L){s<-new_sics(dat$y,dat$X,x$parameter$d)$selected;stopifnot(identical(a$screen,s),a$metric$CR==length(intersect(s,dat$support))/length(dat$support),a$metric$missing==length(setdiff(dat$support,s)))}else{
    mt<-acc_metrics(list(ok=TRUE,fit=a$fit),dat);if(stage==2L){mt$coefficient_rmse<-NA_real_;mt$coefficient_sse<-NA_real_;mt$metric_version<-'IC1_prefix_CR_PCE_HD_only'};stopifnot(identical(mt,a$metric))
    if(z$replicate%in%c(1L,100L)){replay<-if(stage==2L)prefix42(dat$y,dat$X,x$parameter,NULL)else acc_fit(dat$y,dat$X,x$parameter,NULL);stopifnot(identical(replay,a$fit))}
   }
  }
 }
 summary42(x)
}
