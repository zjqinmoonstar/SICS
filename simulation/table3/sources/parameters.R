source('../inherited/lrs_core.R')
source('../inherited/sics_ic_core.R')

acc_grid <- function() {
 do.call(rbind,lapply(c(.82,.86),function(b){
  g<-expand.grid(ad=2:5,multiplier=c(1.8,2,2.5),ah=400^0.2*seq(1,8,.5),aM=c(.125,.25,.5),
                 a1=c(.01,.1,1),a2=c(.01,.1,1),KEEP.OUT.ATTRS=FALSE)
  cbind(data.frame(family=rep(paste0('omega05_beta1_',100*b),nrow(g)),alpha=.2,beta1=b,beta2=.5),g)
 }))
}
acc_parameters <- function(g,n,p) {
 g$d<-pmin(p,ceiling(g$multiplier*(floor(g$ad*log(n))+1)))
 g$h<-floor(g$ah*n^g$alpha);g$M<-ceiling(g$aM*log(n)^1.5)
 g$omega1<-g$a1*n^g$beta1
 g$legal<-g$h>g$d+1 & n-2*g$h+1 >= (g$M-1)*(2*g$h-1)+1
 g
}
acc_plan <- function(n,p,grid=acc_grid()) {
 stopifnot(n>p+1,p>=1)
 folds<-lapply(1:5,function(k){v<-which((seq_len(n)-1)%%5==k-1);list(train=setdiff(seq_len(n),v),validation=v)})
 sizes<-c(n,vapply(folds,function(f)length(f$train),integer(1)))
 domains<-lapply(sizes,function(s)acc_parameters(grid,s,p))
 legal<-Reduce('&',lapply(domains,function(g)g$legal))
 domains<-lapply(domains,function(g)g[legal,,drop=FALSE]);grid<-grid[legal,,drop=FALSE]
 if(!nrow(grid))stop('No common legal tuple')
 # Compare actual values at all sizes. beta2 functions hashed over all possible ni.
 signatures<-lapply(seq_along(sizes),function(k){
  g<-domains[[k]];pairs<-unique(g[,c('a2','beta2')]);ph<-vapply(seq_len(nrow(pairs)),function(i)
   digest::digest(pairs$a2[i]*seq.int(2,sizes[k])^pairs$beta2[i],algo='sha256'),character(1))
  q<-match(paste(g$a2,g$beta2),paste(pairs$a2,pairs$beta2))
  paste(g$d,g$h,g$M,sprintf('%a',g$omega1),ph[q],sep=':')
 })
 sig<-do.call(paste,c(signatures,sep='|'))
 # Keep distinct comparison arms even if a finite signature is identical.
 retain<-!duplicated(paste(grid$family=='baseline',sig))
 domains<-lapply(domains,function(g)g[retain,,drop=FALSE]);grid<-grid[retain,,drop=FALSE]
 grid$key<-paste0('acc_',seq_len(nrow(grid)))
 list(grid=grid,domains=domains,folds=folds,sizes=sizes,
      raw_n=sum(legal),duplicates_removed=sum(!retain),n=n,p=p)
}
acc_memo <- function(cache,key,calculate) {
 if(is.null(cache))return(calculate())
 if(exists(key,cache,inherits=FALSE))return(get(key,cache,inherits=FALSE))
 value<-calculate();assign(key,value,cache);value
}
acc_two_ic <- function(y,X,selected,breaks,omega1,omega2,cache=NULL) {
 n<-length(y);d<-length(selected)
 rss<-function(s,e,g)acc_memo(cache,paste('rss',s,e,paste(g,collapse=','),sep=':'),function()
  new_ols(y[seq.int(s,e)],X[seq.int(s,e),g,drop=FALSE])$rss)
 obj1<-function(b){pt<-c(1L,sort(b),n+1L)
  sum(vapply(seq_len(length(pt)-1L),function(i)rss(pt[i],pt[i+1]-1L,selected),numeric(1)))+length(b)*omega1}
 bp<-acc_memo(cache,paste('bp',d,paste(breaks,collapse=','),sprintf('%a',omega1),sep=':'),function()new_delete(breaks,obj1))
 pt<-c(1L,bp$kept,n+1L)
 regimes<-lapply(seq_len(length(pt)-1L),function(i){
  s<-pt[i];e<-pt[i+1]-1L;pen<-omega2(e-s+1L)
  acc_memo(cache,paste('vs',d,s,e,sprintf('%a',pen),sep=':'),function(){
   vs<-new_delete(selected,function(g)rss(s,e,g)+length(g)*pen)
   list(selected=vs$kept,fit=new_ols(y[s:e],X[s:e,vs$kept,drop=FALSE]),path=vs$path,penalty=pen)
  })
 })
 list(breaks=bp$kept,break_path=bp$path,regimes=regimes)
}
acc_fit <- function(y,X,theta,cache=NULL) {
 n<-length(y);X<-as.matrix(X)
 s<-acc_memo(cache,paste0('screen:',theta$d),function()new_sics(y,X,theta$d))
 z<-X[,s$selected,drop=FALSE]
 scan<-acc_memo(cache,paste('scan',theta$d,theta$h,sep=':'),function()lrs_candidates(y,z,theta$h,1L))
 if(!scan$ok)stop(paste('LRS',scan$reason))
 b<-lrs_select_scores(scan$centers,scan$scores,theta$h,theta$M)
 if(!b$ok)stop(paste('LRS',b$reason))
 w1<-theta$a1*n^theta$beta1;w2<-function(ni)theta$a2*ni^theta$beta2
 ans<-acc_two_ic(y,X,s$selected,b$breaks,w1,w2,cache)
 ans$screen<-s$selected;ans$preliminary<-b$breaks;ans$scale<-1
 ans$actual<-list(n=n,d=theta$d,h=theta$h,M=theta$M,omega1=w1,
  ni=diff(c(1,ans$breaks,n+1)),omega2=vapply(ans$regimes,function(r)r$penalty,numeric(1)))
 ans
}
acc_predict <- function(fit,X,train_times,validation_times) {
 boundaries<-if(length(fit$breaks))vapply(fit$breaks,function(b)mean(train_times[c(b-1L,b)]),numeric(1)) else numeric()
 regime<-findInterval(validation_times,boundaries)+1L
 vapply(seq_along(validation_times),function(i){r<-fit$regimes[[regime[i]]];r$fit$intercept+sum(X[i,r$selected]*r$fit$beta)},numeric(1))
}
acc_cv <- function(y,X,grid=acc_grid(),use_cache=TRUE,progress=FALSE) {
 X<-as.matrix(X);n<-length(y);stopifnot(nrow(X)==n,all(is.finite(c(y,X))))
 plan<-acc_plan(n,ncol(X),grid);J<-nrow(plan$grid)
 losses<-matrix(Inf,J,5);errors<-matrix('',J,5)
 for(k in 1:5){
  f<-plan$folds[[k]];cache<-if(use_cache)new.env(parent=emptyenv()) else NULL
  for(j in seq_len(J)){
   losses[j,k]<-tryCatch({fit<-acc_fit(y[f$train],X[f$train,,drop=FALSE],plan$domains[[k+1]][j,],cache)
    sum((y[f$validation]-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation))^2)
   },error=function(e){errors[j,k]<<-conditionMessage(e);Inf})
   if(progress && (j%%250==0 || j==J)){cat('FOLD',k,'CANDIDATE',j,'OF',J,format(Sys.time()),'\n');flush.console()}
  }
  rm(cache);gc(FALSE)
 }
 scores<-rowSums(losses)/n
 select<-function(ix){
  if(!any(is.finite(scores[ix])))return(list(ok=FALSE,reason='all_candidates_failed'))
  j<-ix[which.min(scores[ix])];theta<-plan$domains[[1]][j,]
  ans<-tryCatch({
   fit<-acc_fit(y,X,theta,new.env(parent=emptyenv()))
   fold_actual<-lapply(1:5,function(k){f<-plan$folds[[k]]
    a<-acc_fit(y[f$train],X[f$train,,drop=FALSE],plan$domains[[k+1]][j,],new.env(parent=emptyenv()))
    check<-sum((y[f$validation]-acc_predict(a,X[f$validation,,drop=FALSE],f$train,f$validation))^2)
    stopifnot(identical(check,losses[j,k]));a$actual})
   list(ok=TRUE,fit=fit,selected_index=j,theta=theta,cv_loss=scores[j],fold_actual=fold_actual)
  },error=function(e)list(ok=FALSE,reason='selected_refit_failed',detail=conditionMessage(e)))
  ans
 }
 arms<-list(baseline=select(which(plan$grid$family=='baseline')),lower=select(which(plan$grid$family!='baseline')))
 list(arms=arms,scores=scores,fold_sse=losses,errors=errors,plan=plan)
}
