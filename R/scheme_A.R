# SICS Scheme A: frozen joint-CV / joint1SE implementation.
# This single file inlines vendor_r06.R -> A_core.R -> joint_core.R.
# All original function definitions, constants and definition order are retained.
# Only command-line path setup and source() loaders are removed.
# The LAST fit_A definition is the current joint-CV implementation.
# Usage: source("R/scheme_A.R"); result <- fit_A(list(y=y, X=X))
# External CRAN dependencies remain jsonlite and digest. No data are bundled.
# See SOURCE_MANIFEST.json and tests/verify_equivalence.R.

# ---- Inlined vendor_r06.R ----
# R06 v1.0 function-only extraction. See vendor_map.tsv for provenance.
candidates_new <- c(1.75,1.8,1.85,1.9,1.95,2.0,2.05,2.1,2.15,2.2,2.25,2.3)
# SOURCE inherited/sics_ic_core.R:2
new_ols <- function(y,X) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 if(nrow(X)!=n || n<=p+1L || any(!is.finite(c(y,X))))return(list(ok=FALSE,rss=Inf,reason='sample'))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-')
 if(!p)return(list(ok=TRUE,rss=sum(yc^2),beta=numeric(),intercept=mean(y)))
 sc<-sqrt(colSums(xc^2));if(any(sc==0))return(list(ok=FALSE,rss=Inf,reason='rank'))
 z<-sweep(xc,2,sc,'/');q<-qr(z,tol=max(n,p)*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<p)return(list(ok=FALSE,rss=Inf,reason='rank'))
 b<-drop(qr.coef(q,yc))/sc
 list(ok=TRUE,rss=sum(qr.resid(q,yc)^2),beta=b,intercept=mean(y)-sum(colMeans(X)*b))
}

# SOURCE inherited/sics_ic_core.R:13
new_sics <- function(y,X,d) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 stopifnot(nrow(X)==n,p<n,d>=1,d<=p,d==as.integer(d),all(is.finite(c(y,X))))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-');sc<-sqrt(colSums(xc^2))
 if(sum(yc^2)==0 || any(sc==0))stop('SICS degenerate sample')
 z<-sweep(xc,2,sc,'/');s<-svd(z)
 if(min(s$d)<=max(n,p)*.Machine$double.eps*max(s$d))stop('SICS rank failure')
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
    z<-cbind(1,X[ix,,drop=FALSE]); norms<-sqrt(colSums(z^2))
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
 n<-length(y);p<-ncol(X);ds<-seq.int(ceiling(2.5*log(n)),floor(5*log(n)));stopifnot(min(ds)>=1,max(ds)<p,min(ds)<=max(ds))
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
 pen<-a2*sqrt(length(y))
 vs<-new_delete(selected,function(g)new_ols(y,X[,g,drop=FALSE])$rss+length(g)*pen)
 fit<-new_ols(y,X[,vs$kept,drop=FALSE]);if(!isTRUE(fit$ok))stop('IC2_OLS_FAILED')
 list(selected=vs$kept,fit=fit,path=vs$path,penalty=pen)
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
  details[[s]]<-list(ids=ids,folds=fs,sse=SSE,counts=counts,loss=L,choice=choice,errors=errors)
 }
 list(candidates=candidates,a2=chosen,breaks=prefix$breaks,screen=prefix$screen,details=details,
      criterion='For each fixed full-sample regime separately: minimum RMS of five within-regime heldout MSE, exact ties mean MSE then ascending a2 index; conditional CV, not full-pipeline out-of-fold risk.')
}


# ---- Inlined A_core.R ----
library(jsonlite)
mode<-'nested'
score_cache<-new.env(parent=emptyenv())
select_ch<-function(centers,scores,h,Ch,n){
 # Submitted U(S,r): [s-r,s+r), includes boundaries 1,n.
 # Integer tenths avoid floating ambiguity at exact grid boundaries.
 ct<-10L*centers;radius<-as.integer(round(10*Ch))*h
 available<-rep(TRUE,length(centers))
 for(b in c(1L,n))available[ct>=10L*b-radius & ct<10L*b+radius]<-FALSE
 chosen<-integer()
 for(k in 1:10){ix<-which(available);if(!length(ix))break;j<-ix[which.max(scores[ix])];b<-centers[j];chosen<-c(chosen,b);available[ct>=10L*b-radius & ct<10L*b+radius]<-FALSE}
 chosen
}
make_path<-function(y,X,d,ah,Ch){
 n<-length(y);h<-as.integer(floor(ah*n^.2));if(h<=d+1L||2L*h>n)stop('ILLEGAL_H')
 key<-digest::digest(list(y,X,d,h),algo='xxhash64')
 if(exists(key,envir=score_cache,inherits=FALSE))v<-get(key,envir=score_cache)else{
  selected<-new_sics(y,X,d)$selected;z<-X[,selected,drop=FALSE];scan<-lrs_candidates(y,z,h,1L)
  if(is.null(scan$centers)||is.null(scan$scores))stop('LOCAL_RSS_FAILED')
  v<-list(selected=selected,centers=scan$centers,scores=scan$scores);assign(key,v,envir=score_cache)
 }
 ord<-select_ch(v$centers,v$scores,h,Ch,n);if(!length(ord))stop('NO_SCAN_POINT')
 list(order=ord,selected=v$selected,h=h,Ch=Ch)
}
prefix_fit<-function(y,X,path,q){
 if(q>length(path$order))stop('PREFIX_EXHAUSTED')
 bp<-if(q)sort(path$order[seq_len(q)])else integer();pt<-c(1L,bp,length(y)+1L)
 regimes<-lapply(seq_len(length(pt)-1L),function(k){ix<-pt[k]:(pt[k+1L]-1L);f<-new_ols(y[ix],X[ix,path$selected,drop=FALSE]);if(!f$ok)stop('OLS_FAILED');list(selected=path$selected,fit=f)})
 list(breaks=bp,regimes=regimes)
}
path_rss<-function(y,X,path){
 z<-X[,path$selected,drop=FALSE]
 vapply(0:length(path$order),function(q)new_segment_rss(y,z,if(q)sort(path$order[seq_len(q)])else integer()),numeric(1))
}
ratio_count<-function(rss,rho){dd<--diff(rss);stopifnot(all(is.finite(dd)),all(dd>=-1e-6));r<-(dd[-1]+rho)/(dd[-length(dd)]+rho);low<-which(r<=.5)+1L;list(q=if(length(low))max(low)-1L else length(dd),ratios=r,fallback=!length(low))}
fold_loss<-function(y,X,f,path,q){fit<-prefix_fit(y[f$train],X[f$train,,drop=FALSE],path,q);p<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);mean((y[f$validation]-p)^2)}
match_count<-function(a,b,tolerance){
 a<-sort(a);b<-sort(b);i<-j<-1L;m<-0L
 while(i<=length(a)&&j<=length(b)){
  if(abs(a[i]-b[j])<=tolerance){m<-m+1L;i<-i+1L;j<-j+1L}else if(a[i]<b[j])i<-i+1L else j<-j+1L
 };m
}
select_h<-function(y,X,d,method,ahs=seq(5,12,.5),Chs=seq(1.5,2,.1)){
 n<-length(y);outer<-c(fold30(n,5L),fold30(n,10L));sizes<-c(n,vapply(outer,function(f)length(f$train),integer(1)))
 if(method=='nested')sizes<-c(sizes,unlist(lapply(outer,function(f)vapply(fold30(length(f$train),5L),function(g)length(g$train),integer(1)))))
 legal<-vapply(ahs,function(a)all(floor(a*sizes^.2)>d+1L & 2*floor(a*sizes^.2)<=sizes),logical(1));ahs<-ahs[legal]
 if(!length(ahs))stop('NO_LEGAL_H')
 grid<-expand.grid(ah=ahs,Ch=Chs);ahs<-grid$ah;chs<-grid$Ch
 paths<-lapply(outer,function(f)lapply(seq_along(ahs),function(j)tryCatch(make_path(y[f$train],X[f$train,,drop=FALSE],d,ahs[j],chs[j]),error=function(e)NULL)))
 if(method=='stability'){
  scores<-rep(-Inf,length(ahs));tolerance<-sqrt(n)
  for(j in seq_along(ahs)){
   if(any(vapply(paths,function(p)is.null(p[[j]]),logical(1))))next
   mapped<-lapply(seq_along(outer),function(k){p<-paths[[k]][[j]]$order;tt<-outer[[k]]$train;(tt[p-1L]+tt[p])/2})
   pair<-combn(seq_along(mapped),2L);v<-numeric()
   for(k in seq_len(ncol(pair)))for(q in 1:10){a<-head(mapped[[pair[1,k]]],q);b<-head(mapped[[pair[2,k]]],q);v<-c(v,match_count(a,b,tolerance)/q)}
   scores[j]<-mean(v)
  }
  good<-which(is.finite(scores));if(!length(good))stop('NO_STABLE_H');j<-good[order(-scores[good],ahs[good],chs[good])[1]]
  list(ah=ahs[j],Ch=chs[j],grid=grid,scores=scores,selected=j,outer=outer,paths=lapply(paths,function(p)p[[j]]),tolerance=tolerance)
 }else{
  loss<-matrix(Inf,length(ahs),length(outer));chosen_q<-matrix(NA_integer_,length(ahs),length(outer))
  for(k in seq_along(outer)){
   f<-outer[[k]];yy<-y[f$train];xx<-X[f$train,,drop=FALSE];inner<-fold30(length(yy),5L)
   # Inner labels never use outer validation outcomes. q is chosen separately for each h.
   for(j in seq_along(ahs)){
    if(is.null(paths[[k]][[j]]))next
    il<-matrix(Inf,11L,5L)
    for(l in 1:5){g<-inner[[l]];p<-tryCatch(make_path(yy[g$train],xx[g$train,,drop=FALSE],d,ahs[j],chs[j]),error=function(e)NULL);if(is.null(p))next
     for(q in 0:min(10L,length(p$order)))il[q+1L,l]<-tryCatch(fold_loss(yy,xx,g,p,q),error=function(e)Inf)
    }
    good<-which(rowSums(is.finite(il))==5L);if(!length(good))next
    q<-good[order(rowMeans(il)[good],good)[1]]-1L;chosen_q[j,k]<-q
    loss[j,k]<-tryCatch(fold_loss(y,X,f,paths[[k]][[j]],q),error=function(e)Inf)
   }
  }
  scores<-rowMeans(loss);good<-which(is.finite(scores));if(!length(good))stop('NO_VALID_NESTED_H');j<-good[order(scores[good],ahs[good],chs[good])[1]]
  list(ah=ahs[j],Ch=chs[j],grid=grid,scores=scores,selected=j,loss=loss,chosen_q=chosen_q,outer=outer,paths=lapply(paths,function(p)p[[j]]))
 }
}
select_a1<-function(y,X,hcv,a1s=seq(2.5,13,1.5)){
 L<-matrix(Inf,length(a1s),length(hcv$outer))
 for(k in seq_along(hcv$outer)){f<-hcv$outer[[k]];p<-hcv$paths[[k]];rss<-path_rss(y[f$train],X[f$train,,drop=FALSE],p)
  for(j in seq_along(a1s))L[j,k]<-tryCatch({z<-ratio_count(rss,a1s[j]*sqrt(length(f$train)));fold_loss(y,X,f,p,z$q)},error=function(e)Inf)
 }
 scores<-rowMeans(L);good<-which(is.finite(scores));if(!length(good))stop('NO_VALID_A1')
 best<-good[order(scores[good],a1s[good])[1]]
 # Heuristic 1-SE tolerance across dependent validation folds; not an inferential CI.
 se<-sd(L[best,])/sqrt(ncol(L));eligible<-good[scores[good]<=scores[best]+se]
 Q<-matrix(NA_integer_,length(a1s),length(hcv$outer))
 for(k in seq_along(hcv$outer)){f<-hcv$outer[[k]];p<-hcv$paths[[k]];rss<-path_rss(y[f$train],X[f$train,,drop=FALSE],p)
  for(jj in eligible)Q[jj,k]<-ratio_count(rss,a1s[jj]*sqrt(length(f$train)))$q
 }
 complexity<-rowMeans(Q);j<-eligible[order(complexity[eligible],scores[eligible],a1s[eligible])[1]]
 list(a1=a1s[j],grid=a1s,loss=L,scores=scores,selected=j,min_loss_index=best,tolerance=se,eligible=eligible,fold_q=Q,complexity=complexity)
}


fit_A<-function(dat){T<-length(dat$y)
 phase<-'screen30';d<-screen30(dat$y,dat$X);phase<-'select h';hc<-select_h(dat$y,dat$X,d$d,mode)
 phase<-'select a1';ac<-select_a1(dat$y,dat$X,hc);phase<-'ratio'
 p<-make_path(dat$y,dat$X,d$d,hc$ah,hc$Ch);rss<-path_rss(dat$y,dat$X,p);rho<-ac$a1*sqrt(T);rc<-ratio_count(rss,rho);bp<-sort(head(p$order,rc$q))
 bp0<-bp
 phase<-'IC1';z<-dat$X[,p$selected,drop=FALSE];objective<-function(b)new_segment_rss(dat$y,z,b)+length(b)*rho
 ic1<-new_delete(bp0,objective);bp<-ic1$kept
 # Independent base-R QR reconstruction of the complete greedy deletion path.
 independent<-function(b){pt<-c(1L,sort(b),T+1L);sum(vapply(seq_len(length(pt)-1L),function(k){ix<-pt[k]:(pt[k+1L]-1L);a<-cbind(1,z[ix,,drop=FALSE]);q<-qr(a,tol=1e-10);stopifnot(q$rank==ncol(a));sum(qr.resid(q,dat$y[ix])^2)},numeric(1)))+length(b)*rho}
 current<-sort(bp0);indpath<-list(current)
 while(length(current)){v<-vapply(seq_along(current),function(j)independent(current[-j]),numeric(1));j<-which.min(v);if(v[j]>independent(current))break;current<-current[-j];indpath[[length(indpath)+1L]]<-current}
 stopifnot(identical(as.integer(current),as.integer(bp)),length(indpath)==length(ic1$path))
 for(k in seq_along(ic1$path))stopifnot(identical(as.integer(indpath[[k]]),as.integer(ic1$path[[k]]$kept)),abs(independent(indpath[[k]])-ic1$path[[k]]$ic)<1e-6+1e-8*abs(ic1$path[[k]]$ic))
 prefix<-list(breaks=bp,screen=p$selected,actual=list())
 phase<-'a2 CV';a2cv<-reference_cv(dat$y,dat$X,prefix);phase<-'IC2';fit<-final32(dat$y,dat$X,list(prefix=prefix,stage3=a2cv))

list(screen=d,hcv=hc,a1cv=ac,a2cv=a2cv,fit=fit,IC1=ic1,before=bp0,path=p,rss=rss,ratio=rc,rho=rho)}

# ---- Inlined joint_core.R ----
select_joint<-function(y,X,full_screen){
 n<-length(y);outer<-c(fold30(n,5L),fold30(n,10L))
 # Each outer training sample selects d using only its own nested screen30 folds.
 screens<-lapply(outer,function(f)screen30(y[f$train],X[f$train,,drop=FALSE]))
 ds<-vapply(screens,function(s)s$d,integer(1));sizes<-vapply(outer,function(f)length(f$train),integer(1))
 ahs<-seq(5,12,.5);Chs<-seq(1.5,2,.1);a1s<-seq(2.5,13,1.5)
 # Preserve the frozen A inner-size legality restriction, and also require legality
 # for the genuinely training-only screening dimensions used in this experiment.
 legacy_sizes<-c(n,sizes,unlist(lapply(outer,function(f)vapply(fold30(length(f$train),5L),function(g)length(g$train),integer(1)))))
 legal<-vapply(ahs,function(a)all(floor(a*legacy_sizes^.2)>full_screen$d+1L & 2*floor(a*legacy_sizes^.2)<=legacy_sizes) && all(floor(a*sizes^.2)>ds+1L),logical(1))
 ahs<-ahs[legal];if(!length(ahs))stop('NO_COMMON_LEGAL_JOINT_GRID')
 hg<-expand.grid(ah=ahs,Ch=Chs);grid<-expand.grid(hindex=seq_len(nrow(hg)),a1=a1s);grid$ah<-hg$ah[grid$hindex];grid$Ch<-hg$Ch[grid$hindex]
 L<-matrix(Inf,nrow(grid),length(outer));Q<-matrix(NA_integer_,nrow(grid),length(outer));errors<-matrix('',nrow(grid),length(outer))
 for(k in seq_along(outer)){
  f<-outer[[k]];stopifnot(!length(intersect(f$train,f$validation)),identical(sort(c(f$train,f$validation)),seq_len(n)))
  yy<-y[f$train];xx<-X[f$train,,drop=FALSE]
  for(hj in seq_len(nrow(hg))){
   pp<-tryCatch(make_path(yy,xx,ds[k],hg$ah[hj],hg$Ch[hj]),error=function(e)e)
   ids<-which(grid$hindex==hj)
   if(inherits(pp,'error')){errors[ids,k]<-conditionMessage(pp);next}
   rss<-path_rss(yy,xx,pp);z<-xx[,pp$selected,drop=FALSE];memo<-new.env(parent=emptyenv())
   rr<-function(bp){key<-paste0('bp:',paste(sort(bp),collapse=','));if(!exists(key,memo,inherits=FALSE))assign(key,new_segment_rss(yy,z,bp),memo);get(key,memo)}
   for(j in ids)tryCatch({
    rho<-grid$a1[j]*sqrt(length(yy));rc<-ratio_count(rss,rho);bp<-sort(head(pp$order,rc$q));ic<-new_delete(bp,function(b)rr(b)+length(b)*rho)
    pts<-c(1L,ic$kept,length(yy)+1L);regs<-lapply(seq_len(length(pts)-1L),function(s){ix<-pts[s]:(pts[s+1L]-1L);fit<-new_ols(yy[ix],z[ix,,drop=FALSE]);if(!fit$ok)stop('JOINT_POST_IC1_OLS_FAILED');list(selected=pp$selected,fit=fit)})
    fit<-list(breaks=ic$kept,regimes=regs);prediction<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);loss<-mean((y[f$validation]-prediction)^2);stopifnot(is.finite(loss))
    L[j,k]<-loss;Q[j,k]<-length(ic$kept)
   },error=function(e){errors[j,k]<<-conditionMessage(e)})
  }
 }
 good<-which(rowSums(is.finite(L))==length(outer));if(!length(good))stop('NO_VALID_JOINT_CANDIDATE')
 scores<-rowMeans(L);best<-good[order(scores[good],grid$ah[good],grid$Ch[good],grid$a1[good])[1]]
 tolerance<-sd(L[best,])/sqrt(ncol(L));eligible<-good[scores[good]<=scores[best]+tolerance];complexity<-rowMeans(Q)
 j<-eligible[order(complexity[eligible],scores[eligible],grid$ah[eligible],grid$Ch[eligible],grid$a1[eligible])[1]]
 list(ah=grid$ah[j],Ch=grid$Ch[j],a1=grid$a1[j],grid=grid,scores=scores,loss=L,fold_q=Q,complexity=complexity,errors=errors,selected=j,min_loss_index=best,tolerance=tolerance,eligible=eligible,outer=outer,training_screens=screens,training_d=ds)
}

fit_A<-function(dat){T<-length(dat$y)
 phase<-'screen30';d<-screen30(dat$y,dat$X);phase<-'joint CV';hc<-select_joint(dat$y,dat$X,d);ac<-hc;phase<-'ratio'
 p<-make_path(dat$y,dat$X,d$d,hc$ah,hc$Ch);rss<-path_rss(dat$y,dat$X,p);rho<-ac$a1*sqrt(T);rc<-ratio_count(rss,rho);bp<-sort(head(p$order,rc$q))
 bp0<-bp
 phase<-'IC1';z<-dat$X[,p$selected,drop=FALSE];objective<-function(b)new_segment_rss(dat$y,z,b)+length(b)*rho
 ic1<-new_delete(bp0,objective);bp<-ic1$kept
 # Independent base-R QR reconstruction of the complete greedy deletion path.
 independent<-function(b){pt<-c(1L,sort(b),T+1L);sum(vapply(seq_len(length(pt)-1L),function(k){ix<-pt[k]:(pt[k+1L]-1L);a<-cbind(1,z[ix,,drop=FALSE]);q<-qr(a,tol=1e-10);stopifnot(q$rank==ncol(a));sum(qr.resid(q,dat$y[ix])^2)},numeric(1)))+length(b)*rho}
 current<-sort(bp0);indpath<-list(current)
 while(length(current)){v<-vapply(seq_along(current),function(j)independent(current[-j]),numeric(1));j<-which.min(v);if(v[j]>independent(current))break;current<-current[-j];indpath[[length(indpath)+1L]]<-current}
 stopifnot(identical(as.integer(current),as.integer(bp)),length(indpath)==length(ic1$path))
 for(k in seq_along(ic1$path))stopifnot(identical(as.integer(indpath[[k]]),as.integer(ic1$path[[k]]$kept)),abs(independent(indpath[[k]])-ic1$path[[k]]$ic)<1e-6+1e-8*abs(ic1$path[[k]]$ic))
 prefix<-list(breaks=bp,screen=p$selected,actual=list())
 phase<-'a2 CV';a2cv<-reference_cv(dat$y,dat$X,prefix);phase<-'IC2';fit<-final32(dat$y,dat$X,list(prefix=prefix,stage3=a2cv))

list(screen=d,hcv=hc,a1cv=ac,a2cv=a2cv,fit=fit,IC1=ic1,before=bp0,path=p,rss=rss,ratio=rc,rho=rho)}

# ---- Original frozen DGP functions (unchanged) ----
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


# Reusable input generation, execution and criteria. Frozen fit_A above is unchanged.
scheme_A_table1_jobs <- function() {
  rows <- list(); cell <- 0L
  for (T in c(400L,500L,600L)) for (jp in 2:4) for (dgp in 1:3) {
    cell <- cell+1L
    rows[[cell]] <- data.frame(id=(cell-1L)*200L+1:200,cell=cell,T=T,jp=jp,dgp=dgp,
      rep=1:200,seed=731000000L+cell*10000L+1:200)
  }
  do.call(rbind,rows)
}

scheme_A_table1_config <- function(job) {
  T <- as.integer(job$T); pz <- as.integer(floor((job$jp+1)*T^.45)+1L)
  rf <- as.integer(floor((job$jp+3)*log(T))+1L); K <- job$dgp+2L
  codex_config(T=T,pz=pz,pw=pz,rF=rf,breaks=as.integer(floor(T*(1:(K-1))/K))+1L)
}

scheme_A_generate <- function(configuration, seed, table1_positive_half=FALSE) {
  dat <- codex_generate(configuration,seed)
  if (isTRUE(table1_positive_half)) {
    # Exactly the transformation in the original export_inputs.R.
    T <- configuration$T; pz <- configuration$pz; K <- length(dat$breaks)+1L
    target<-floor(2*pz/5)+1L;seg<-findInterval(1:T,dat$breaks)+1L
    before<-rep(c(-.5,1),length.out=K)[seg];after<-rep(c(.5,1),length.out=K)[seg]
    stopifnot(identical(as.numeric(dat$truth[,target]),before))
    dat$y<-dat$y+dat$X[,target]*(after-before);dat$truth[,target]<-after
  }
  dat
}

scheme_A_validate_data <- function(dat) {
  stopifnot(is.list(dat),is.numeric(dat$y),is.matrix(dat$X),is.numeric(dat$X),
    is.matrix(dat$truth),is.numeric(dat$truth),length(dat$y)==nrow(dat$X),
    identical(dim(dat$truth),dim(dat$X)),all(is.finite(c(dat$y,dat$X,dat$truth))))
  n <- length(dat$y); p <- ncol(dat$X); bp <- dat$breaks
  stopifnot(is.numeric(bp),all(bp==as.integer(bp)),identical(bp,sort(unique(bp))),
    all(bp>=2L & bp<=n),is.numeric(dat$support),!anyDuplicated(dat$support),
    identical(sort(as.integer(dat$support)),as.integer(which(colSums(abs(dat$truth))>0))))
  pt <- c(1L,bp,n+1L)
  for(k in seq_len(length(pt)-1L)) {
    ix <- pt[k]:(pt[k+1L]-1L)
    if(any(dat$truth[ix,,drop=FALSE] != matrix(dat$truth[pt[k],],length(ix),p,byrow=TRUE)))
      stop('Truth coefficients must be piecewise constant within the declared true regimes')
  }
  invisible(TRUE)
}

scheme_A_criteria <- function(dat, result) {
  scheme_A_validate_data(dat)
  n<-length(dat$y);p<-ncol(dat$X);K<-length(dat$breaks)+1L
  fit<-result$fit;bp<-fit$breaks;pt<-c(1L,bp,n+1L);truthpt<-c(1L,dat$breaks,n+1L)
  path<-matrix(0,n,p)
  for(k in seq_along(fit$regimes)) {
    r<-fit$regimes[[k]]
    if(length(r$selected))path[pt[k]:(pt[k+1]-1L),r$selected]<-matrix(r$fit$beta,pt[k+1]-pt[k],length(r$selected),byrow=TRUE)
  }
  mse<-mean(rowSums((path-dat$truth)^2));correct<-length(bp)==length(dat$breaks)
  err<-if(correct)vapply(seq_along(fit$regimes),function(k){r<-fit$regimes[[k]];sum((r$fit$beta-dat$truth[truthpt[k],r$selected])^2)},numeric(1))else numeric()
  # Full-vector regime error for the displayed manuscript formula, separate from worker RMSE.
  paper_err<-if(correct)vapply(seq_along(fit$regimes),function(k) {
    r<-fit$regimes[[k]];beta<-numeric(p);beta[r$selected]<-r$fit$beta
    sum((beta-dat$truth[truthpt[k],])^2)
  },numeric(1))else numeric()
  # Table1 has nonempty true breaks. Explicit extension: d(empty,empty)=0;
  # exactly one empty set gives Inf. No finite-only replacement.
  hd<-if(length(bp)&&length(dat$breaks)){dd<-abs(outer(bp,dat$breaks,'-'));max(apply(dd,1,min),apply(dd,2,min))}else if(!length(bp)&&!length(dat$breaks))0 else Inf
  list(CR=if(length(dat$support))length(intersect(result$path$selected,dat$support))/length(dat$support)else NA_real_,
    PCE=correct,HD=hd,HD100=100*hd/n,HD_infinite=is.infinite(hd),
    RMSE_current=if(correct)sqrt(sum(err)/K)else NA_real_,
    paper_regime_SSE=if(correct)sum(paper_err)else NA_real_,
    RMSE_paper_replication=if(correct)sqrt(sum(paper_err))else NA_real_,
    path_mse=mse,full_path_RMSE=sqrt(mse),estimated_breaks=bp,true_breaks=dat$breaks,
    empty_estimate=!length(bp),under=length(bp)<length(dat$breaks),over=length(bp)>length(dat$breaks))
}

scheme_A_run <- function(dat) {
  phase <- 'validate'; started <- proc.time()[['elapsed']]
  ans <- tryCatch({
    scheme_A_validate_data(dat);phase <- 'fit_A';z<-fit_A(dat)
    phase <- 'criteria';crit<-scheme_A_criteria(dat,z)
    list(ok=TRUE,input_sha=digest::digest(list(dat$y,dat$X,dat$truth),algo='sha256'),criteria=crit,result=z)
  },error=function(e)list(ok=FALSE,phase=phase,error=conditionMessage(e),criteria=list(PCE=FALSE)))
  ans$elapsed_seconds <- unname(proc.time()[['elapsed']]-started)
  ans
}

scheme_A_summarize <- function(records) {
  stopifnot(is.list(records),length(records)>0L)
  ok<-records[vapply(records,function(r)isTRUE(r$ok),logical(1))]
  pick<-function(nm)vapply(ok,function(r)as.numeric(r$criteria[[nm]]),numeric(1))
  avg<-function(v)if(length(v))mean(v)else NA_real_
  mcse<-function(v)if(length(v)>1L && all(is.finite(v)))sd(v)/sqrt(length(v))else NA_real_
  cr<-pick('CR');hd<-pick('HD');hd100<-pick('HD100');m<-pick('path_mse')
  current<-pick('RMSE_current');current<-current[!is.na(current)]
  paper<-pick('paper_regime_SSE');paper<-paper[!is.na(paper)]
  pc<-vapply(records,function(r)as.numeric(isTRUE(r$ok)&&isTRUE(r$criteria$PCE)),numeric(1))
  finite<-hd100[is.finite(hd100)];ur<-sqrt(avg(m));Rc<-length(current)
  list(attempts=length(records),returned=length(ok),failures=length(records)-length(ok),
    CR=avg(cr),CR_percent=100*avg(cr),CR_MCSE=mcse(cr),CR_denominator=length(ok),
    PCE=avg(pc),PCE_percent=100*avg(pc),PCE_MCSE=mcse(pc),PCE_denominator=length(records),
    HD=avg(hd),HD100=avg(hd100),HD100_MCSE=mcse(hd100),HD_denominator=length(ok),
    HD100_finite_mean=avg(finite),HD_finite_n=length(finite),HD_inf=sum(is.infinite(hd)),
    RMSE_current=avg(current),RMSE_current_MCSE=mcse(current),RMSE_current_denominator=Rc,
    RMSE_paper_formula_Rc=sqrt(avg(paper)),RMSE_paper_formula_denominator=length(paper),
    RMSE_paper_formula_definition='sqrt(mean over Rc correct-count fits of sum of full-vector regime squared errors)); no division by K',
    URMSE=ur,URMSE_MCSE=if(is.finite(ur)&&ur>0)mcse(m)/(2*ur)else NA_real_,URMSE_denominator=length(ok),
    full_path_mean_RMSE=avg(sqrt(m)),under=sum(pick('under')),over=sum(pick('over')),
    empty_estimates=sum(pick('empty_estimate')),
    denominators='PCE: all attempts (failed=0); CR/HD/URMSE: returned fits; both conditional RMSE variants: correct-count returned fits Rc',
    manuscript_caveat='Section 4.1 conditional RMSE denominator is not explicit; paper_formula_Rc uses explicitly stated Rc and is not the current worker RMSE')
}

scheme_A_json_safe <- function(x) {
  if(is.list(x))return(lapply(x,scheme_A_json_safe))
  if(is.numeric(x)&&any(is.infinite(x))) {
    z<-as.character(x);z[is.na(x)]<-NA_character_;return(z)
  }
  x
}
