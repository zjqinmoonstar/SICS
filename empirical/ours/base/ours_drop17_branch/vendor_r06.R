# R06 v1.0 function-only extraction. See vendor_map.tsv for provenance.
candidates_new <- c(1.75,1.8,1.85,1.9,1.95,2.0,2.05,2.1,2.15,2.2,2.25,2.3)
# SOURCE inherited/sics_ic_core.R:2
new_ols <- function(y,X) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 if(nrow(X)!=n || n<=p+1L || any(!is.finite(c(y,X))))return(list(ok=FALSE,rss=Inf,reason='sample'))
 yc<-if(INCLUDE_INTERCEPT)y-mean(y)else y;xc<-if(INCLUDE_INTERCEPT)sweep(X,2,colMeans(X),'-')else X
 if(!p)return(list(ok=TRUE,rss=sum(yc^2),beta=numeric(),intercept=if(INCLUDE_INTERCEPT)mean(y)else 0))
 sc<-sqrt(colSums(xc^2));if(any(sc==0))return(list(ok=FALSE,rss=Inf,reason='rank'))
 z<-sweep(xc,2,sc,'/');q<-qr(z,tol=max(n,p)*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<p)return(list(ok=FALSE,rss=Inf,reason='rank'))
 b<-drop(qr.coef(q,yc))/sc
 list(ok=TRUE,rss=sum(qr.resid(q,yc)^2),beta=b,intercept=if(INCLUDE_INTERCEPT)mean(y)-sum(colMeans(X)*b)else 0)
}

# SOURCE inherited/sics_ic_core.R:13
new_sics <- function(y,X,d) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 stopifnot(nrow(X)==n,p<n,d>=1,d<=p,d==as.integer(d),all(is.finite(c(y,X))))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-');sc<-sqrt(colSums(xc^2))
 if(sum(yc^2)==0 || any(sc==0))stop('SICS degenerate sample')
 z<-sweep(xc,2,sc,'/');s<-svd(z)
 # Preserve prior empirical user-authorized omission of explicit SICS rank guard; SVD unchanged.
 b<-drop(s$v%*%(crossprod(s$u,yc)/s$d));iv<-rowSums(sweep(s$v,2,s$d,'/')^2)
 gain<-b^2/iv;rss<-sum((yc-z%*%b)^2)
 list(selected=sort(order(-gain,seq_len(p))[seq_len(d)]),cc=1-(rss+gain)/sum(yc^2))
}

# SOURCE inherited/sics_ic_core.R:24
new_segment_rss <- function(y,X,breaks) {
 pts<-c(1L,sort(breaks),length(y)+1L)
 sum(vapply(seq_len(length(pts)-1L),function(i){ix<-seq.int(pts[i],pts[i+1L]-1L);new_ols(y[ix],X[ix,,drop=FALSE])$rss},numeric(1)))
}

# SOURCE inherited/sics_ic_core.R:28
new_delete <- function(initial,objective) {
 kept<-sort(initial);val<-objective(kept);if(!is.finite(val))stop('Initial IC infeasible')
 path<-list(list(kept=kept,ic=val))
 while(length(kept)) {
  v<-vapply(seq_along(kept),function(j)objective(kept[-j]),numeric(1));j<-which.min(v)
  if(!is.finite(v[j]) || v[j]>val)break
  kept<-kept[-j];val<-v[j];path[[length(path)+1L]]<-list(kept=kept,ic=val)
 }
 list(kept=kept,path=path)
}

# SOURCE inherited/sics_ic_core.R:38
new_two_ic <- function(y,X,selected,breaks,omega1,omega2) {
 stopifnot(is.finite(omega1),omega1>=0,is.function(omega2))
 z<-X[,selected,drop=FALSE]
 bp<-new_delete(breaks,function(b)new_segment_rss(y,z,b)+length(b)*omega1)
 pts<-c(1L,bp$kept,length(y)+1L)
 regimes<-lapply(seq_len(length(pts)-1L),function(i){
  ix<-seq.int(pts[i],pts[i+1L]-1L);pen<-omega2(length(ix));stopifnot(is.finite(pen),pen>=0)
  vs<-new_delete(selected,function(g)new_ols(y[ix],X[ix,g,drop=FALSE])$rss+length(g)*pen)
  list(selected=vs$kept,fit=new_ols(y[ix],X[ix,vs$kept,drop=FALSE]),path=vs$path,penalty=pen)
 })
 list(breaks=bp$kept,break_path=bp$path,regimes=regimes)
}

# SOURCE inherited/lrs_core.R:3
lrs_select_scores <- function(centers, scores, h, M) {
  stopifnot(length(centers)==length(scores), length(h)==1L, h>=1L,
            h==as.integer(h), M>=1L, M==as.integer(M),
            !anyDuplicated(centers), all(is.finite(scores)))
  o<-order(centers); centers<-as.integer(centers[o]);scores<-scores[o]
  chosen<-integer(); available<-rep(TRUE,length(centers))
  for(k in seq_len(M)) {
    ix<-which(available)
    if(!length(ix))return(list(ok=FALSE,reason='budget_exhausted',order=chosen,
                               requested=M,achieved=length(chosen)))
    # Exact maximum; exact ties select earliest original time index.
    j<-ix[which.max(scores[ix])]; b<-centers[j]; chosen<-c(chosen,b)
    available[abs(centers-b)<h]<-FALSE
  }
  list(ok=TRUE,breaks=sort(chosen),order=chosen,requested=M,achieved=M)
}

# SOURCE inherited/lrs_core.R:19
lrs_candidates <- function(y,X,h,M) {
  X<-as.matrix(X); n<-length(y); p<-ncol(X)
  stopifnot(nrow(X)==n,all(is.finite(y)),all(is.finite(X)),
            h>=1L,h==as.integer(h),M>=1L,M==as.integer(M))
  if(2*h>n || 2*h<=p+1L)return(list(ok=FALSE,reason='local_sample_size'))
  centers<-seq.int(h+1L,n+1L-h);scores<-numeric(length(centers))
  for(j in seq_along(centers)) {
    b<-centers[j]; ix<-seq.int(b-h,b+h-1L)
    z<-if(INCLUDE_INTERCEPT)cbind(1,X[ix,,drop=FALSE])else X[ix,,drop=FALSE]; norms<-sqrt(colSums(z^2))
    if(any(norms==0))return(list(ok=FALSE,reason='local_rank',center=b))
    # Column scaling changes conditioning, not the fitted OLS subspace.
    z<-sweep(z,2,norms,'/'); tol<-max(dim(z))*.Machine$double.eps
    q<-qr(z,tol=tol,LAPACK=FALSE)
    if(q$rank<ncol(z))return(list(ok=FALSE,reason='local_rank',center=b))
    scores[j]<-sum(qr.resid(q,y[ix])^2)
  }
  ans<-lrs_select_scores(centers,scores,h,M)
  ans$centers<-centers;ans$scores<-scores;ans
}

# SOURCE alpha02_v1/cv.R:11
acc_parameters <- function(g,n,p) {
 g$d<-pmin(p,ceiling(g$multiplier*(floor(g$ad*log(n))+1)))
 g$h<-floor(g$ah*n^g$alpha);g$M<-ceiling(g$aM*log(n)^1.5)
 g$omega1<-g$a1*n^g$beta1
 g$legal<-g$h>g$d+1 & n-2*g$h+1 >= (g$M-1)*(2*g$h-1)+1
 g
}

# SOURCE alpha02_v1/cv.R:41
acc_memo <- function(cache,key,calculate) {
 if(is.null(cache))return(calculate())
 if(exists(key,cache,inherits=FALSE))return(get(key,cache,inherits=FALSE))
 value<-calculate();assign(key,value,cache);value
}

# SOURCE alpha02_v1/cv.R:78
acc_predict <- function(fit,X,train_times,validation_times) {
 boundaries<-if(length(fit$breaks))vapply(fit$breaks,function(b)mean(train_times[c(b-1L,b)]),numeric(1)) else numeric()
 regime<-findInterval(validation_times,boundaries)+1L
 vapply(seq_along(validation_times),function(i){r<-fit$regimes[[regime[i]]];r$fit$intercept+sum(X[i,r$selected]*r$fit$beta)},numeric(1))
}

# SOURCE alpha02_v1/cv.R:46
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

# SOURCE alpha02_v1/cv.R:63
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

# SOURCE autodl_workbench27_balanced_v6/balanced_cv.R:2
bc_parts <- function(squared,regime,K) {
 stopifnot(length(squared)==length(regime),K>=1L,all(regime%in%seq_len(K)),all(is.finite(squared)),all(squared>=0))
 counts<-vapply(seq_len(K),function(k)sum(regime==k),integer(1))
 sse<-vapply(seq_len(K),function(k)sum(squared[regime==k]),numeric(1))
 list(counts=counts,sse=sse,loss=if(any(counts==0L))Inf else mean(sse/counts),reason=if(any(counts==0L))'empty_validation_regime'else'')
}

# SOURCE autodl_workbench27_balanced_v6/balanced_cv.R:8
bc_fold <- function(fit,squared,train_times,validation_times) {
 boundaries<-if(length(fit$breaks))vapply(fit$breaks,function(x)mean(train_times[c(x-1L,x)]),numeric(1))else numeric()
 bc_parts(squared,findInterval(validation_times,boundaries)+1L,length(fit$regimes))
}

# SOURCE iterations/rmse_iter42_tieM_v14/stages.R:6
folds42<-function(n)lapply(1:5,function(k){v<-which((seq_len(n)-1L)%%5L==k-1L);list(train=setdiff(seq_len(n),v),validation=v)})

# SOURCE iterations/rmse_iter42_tieM_v14/stages.R:16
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

# SOURCE iterations/rmse_iter42_tieM_v14/stages.R:27
domains42<-function(grid,n,p,d,folds=NULL){
 fs<-if(is.null(folds))folds42(n)else folds;sz<-c(n,vapply(fs,function(f)length(f$train),integer(1)))
 domains<-lapply(sz,function(nn){g<-acc_parameters(grid,nn,p);g$d<-as.integer(d);g$legal<-g$h>g$d+1L & nn-2*g$h+1 >=(g$M-1)*(2*g$h-1)+1;g})
 keep<-Reduce('&',lapply(domains,function(g)g$legal));domains<-lapply(domains,function(g)g[keep,,drop=FALSE]);grid<-grid[keep,,drop=FALSE]
 if(!nrow(grid))stop('NO_LEGAL_CANDIDATES_FIXED_D')
 sig<-do.call(paste,c(lapply(domains,function(g)paste(g$d,g$h,g$M,sprintf('%a',g$omega1),sprintf('%a',g$a2),sep=':')),sep='|'));ix<-!duplicated(sig)
 list(grid=grid[ix,,drop=FALSE],domains=lapply(domains,function(g)g[ix,,drop=FALSE]),folds=fs)
}

# SOURCE iterations/rmse_iter42_tieM_v14/effective_cv.R:2
penalty_floor42<-function(n)2.5*sqrt(n)

# SOURCE iterations/rmse_iter42_tieM_v14/effective_cv.R:3
penalty_domains42<-function(grid,n,p,d,folds=NULL){
 fs<-if(is.null(folds))folds42(n)else folds
 sizes<-c(n,vapply(fs,function(f)length(f$train),integer(1)))
 keep<-Reduce(`&`,lapply(sizes,function(nn){w<-grid$a1*nn^grid$beta1;is.finite(w)&w>=penalty_floor42(nn)}))
 if(!any(keep))stop('NO_CANDIDATES_ABOVE_PENALTY_FLOOR')
 domains42(grid[keep,,drop=FALSE],n,p,d,fs)
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:16
fold30<-function(n,w){
 id<-((seq_len(n)-1L)%/%w)%%5L
 lapply(0:4,function(k){v<-which(id==k);list(train=setdiff(seq_len(n),v),validation=v)})
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:20
screen30<-function(y,X){
 n<-length(y);p<-ncol(X);ds<-intersect(seq.int(ceiling(2.5*log(n)),floor(5*log(n))),seq_len(p-1L));if(!length(ds))stop('EMPTY_SCREEN_GRID')
 ss<-lapply(c(1L,5L,10L),function(w){a<-which(((seq_len(n)-1L)%/%w)%%2L==0L);b<-setdiff(seq_len(n),a);sets<-lapply(ds,function(d)list(A=new_sics(y[a],X[a,,drop=FALSE],d)$selected,B=new_sics(y[b],X[b,,drop=FALSE],d)$selected));v<-vapply(seq_along(ds),function(j){d<-ds[j];(length(intersect(sets[[j]]$A,sets[[j]]$B))-d*d/p)/(d-d*d/p)},numeric(1));list(width=w,A=a,B=b,sets=sets,scores=v)})
 scores<-rowMeans(do.call(cbind,lapply(ss,`[[`,'scores')));j<-order(-scores,ds)[1L]
 list(d=ds[j],candidates=ds,scores=scores,selected=j,details=ss)
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:26
grid30<-function(n,p,d){
 # Same constant coefficient grid for every T, configuration and raw dataset.
 f<-expand.grid(ah=seq(5,22.5,.5),aM=seq(.10,.65,.05),a1=seq(2.5,13,1.5),KEEP.OUT.ATTRS=FALSE)
 data.frame(family='uniform_coefficients_v32',alpha=.2,beta1=.5,beta2=.5,ad=1,multiplier=1,ah=f$ah,aM=f$aM,a1=f$a1,a2=0)
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:31
pick30<-function(L,M,stage,pooled=L){
 good<-which(rowSums(is.finite(L)&L>=0)==ncol(L));if(!length(good))stop('NO_VALID_CV_CANDIDATE')
 if(stage==2L){s<-rowMeans(L);j<-good[order(s[good],M[good],good)[1L]]}else{
  s<-rep(Inf,nrow(L));for(jj in good){v<-L[jj,];m<-max(v);s[jj]<-if(m==0)0 else m*sqrt(mean((v/m)^2))}
  j<-good[order(s[good],rowMeans(pooled)[good],good)[1L]]
 };list(selected=j,eligible=good,scores=s)
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:38
stage30<-function(y,X,grid,d,stage){
 widths<-if(stage==2L)c(5L,10L)else 1L;cache<-list();L<-pooled<-NULL;first<-NULL
 for(w in widths){
  fs<-fold30(length(y),w);plan<-penalty_domains42(grid,length(y),ncol(X),d,fs);if(is.null(first))first<-plan else stopifnot(identical(first$domains,plan$domains))
  J<-nrow(plan$grid);details<-vector('list',5)
  for(k in 1:5){
   f<-plan$folds[[k]];memo<-new.env(parent=emptyenv());v<-pv<-rep(Inf,J);statistics<-vector('list',J);errors<-rep('',J)
   for(j in seq_len(J))tryCatch({
    t<-plan$domains[[k+1L]][j,];fit<-if(stage==2L)prefix42(y[f$train],X[f$train,,drop=FALSE],t,memo)else acc_fit(y[f$train],X[f$train,,drop=FALSE],t,memo)
    sq<-(y[f$validation]-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation))^2;q<-bc_fold(fit,sq,f$train,f$validation)
    if(any(!is.finite(sq))||any(sq<0)||!is.finite(sum(sq))||sum(q$counts)!=length(sq)||any(!is.finite(q$sse)))stop('INVALID_PREDICTIONS')
    pv[j]<-sum(q$sse)/sum(q$counts);statistics[[j]]<-q
    if(stage==3L&&(any(q$counts<=0)||!is.finite(q$loss)))stop('EMPTY_OR_INVALID_VALIDATION_SEGMENT')
    v[j]<-if(stage==2L)pv[j]else q$loss
   },error=function(e){errors[j]<<-conditionMessage(e)})
   details[[k]]<-list(loss=v,pooled=pv,statistics=statistics,errors=errors)
  }
  a<-do.call(cbind,lapply(details,`[[`,'loss'));b<-do.call(cbind,lapply(details,`[[`,'pooled'));L<-cbind(L,a);pooled<-cbind(pooled,b)
  cache[[length(cache)+1L]]<-list(width=w,plan=plan,details=details)
 }
 ch<-pick30(L,first$domains[[1]]$M,stage,pooled)
 list(stage=stage,choice=ch,loss=L,pooled=pooled,caches=cache,parameter=first$domains[[1]][ch$selected,,drop=FALSE])
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:62
segment_fit32<-function(y,X,selected,a2){
 # v4: a2 is a dimensionless base coefficient; scale exactly once on THIS training regime/fold.
 training_n<-length(y);training_variance<-var(y)
 if(training_n<2L||!is.finite(training_variance)||training_variance<0)stop('INVALID_IC2_TRAINING_VARIANCE')
 a2_effective<-a2*training_variance;pen<-a2_effective*sqrt(training_n)
 vs<-new_delete(selected,function(g)new_ols(y,X[,g,drop=FALSE])$rss+length(g)*pen)
 fit<-new_ols(y,X[,vs$kept,drop=FALSE]);if(!isTRUE(fit$ok))stop('IC2_OLS_FAILED')
 list(selected=vs$kept,fit=fit,path=vs$path,penalty=pen,a2_base=a2,a2_effective=a2_effective,training_n=training_n,training_variance=training_variance,scale_policy='regime_training_sample_variance_n_minus_1')
}

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:68
predict32<-function(r,X)as.numeric(r$fit$intercept+X[,r$selected,drop=FALSE]%*%r$fit$beta)

# SOURCE iterations/rmse_iter42_d5log200_v34/common.R:97
final32<-function(y,X,z){
 f<-z$prefix;pts<-c(1L,f$breaks,length(y)+1L)
 f$regimes<-lapply(seq_len(length(pts)-1L),function(s){ids<-seq.int(pts[s],pts[s+1L]-1L);segment_fit32(y[ids],X[ids,,drop=FALSE],f$screen,z$stage3$a2[s])})
 f$actual$ni<-diff(pts);f$actual$omega2<-vapply(f$regimes,`[[`,numeric(1),'penalty');f
}

# SOURCE iterations/rmse_v34_overnight_r06_20261024/run.R:5
reference_cv<-function(y,X,prefix){
 candidates<-candidates_new;pts<-c(1L,prefix$breaks,length(y)+1L);K<-length(pts)-1L
 details<-vector('list',K);chosen<-numeric(K)
 for(s in seq_len(K)){
  ids<-seq.int(pts[s],pts[s+1L]-1L);fs<-fold30(length(ids),1L)
  SSE<-matrix(Inf,length(candidates),5);counts<-vapply(fs,function(f)length(f$validation),integer(1));errors<-matrix('',length(candidates),5)
  if(any(counts<=0))stop('EMPTY_FIXED_REGIME_VALIDATION')
  for(k in 1:5)for(j in seq_along(candidates))tryCatch({
   tr<-ids[fs[[k]]$train];va<-ids[fs[[k]]$validation]
   r<-segment_fit32(y[tr],X[tr,,drop=FALSE],prefix$screen,candidates[j])
   sq<-(y[va]-predict32(r,X[va,,drop=FALSE]))^2
   if(any(!is.finite(sq))||!is.finite(sum(sq)))stop('INVALID_IC2_VALIDATION')
   SSE[j,k]<-sum(sq)
  },error=function(e){errors[j,k]<<-conditionMessage(e)})
  L<-sweep(SSE,2,counts,'/');choice<-pick30(L,rep(1L,length(candidates)),3L,L)
  chosen[s]<-candidates[choice$selected]
  details[[s]]<-list(ids=ids,folds=fs,sse=SSE,counts=counts,loss=L,choice=choice,errors=errors,base_candidates=candidates,regime_training_variance=var(y[ids]),fold_training_variance=vapply(fs,function(f)var(y[ids[f$train]]),numeric(1)),fold_training_n=vapply(fs,function(f)length(f$train),integer(1)))
 }
 list(candidates=candidates,a2=chosen,breaks=prefix$breaks,screen=prefix$screen,details=details,
      criterion='For each fixed full-sample regime separately: minimum RMS of five within-regime heldout MSE, exact ties mean MSE then ascending a2 index; conditional CV, not full-pipeline out-of-fold risk.')
}

