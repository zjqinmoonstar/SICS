source('../iterations/rmse_iter42_tieM_v14/stages.R')
root34 <- '../iterations/rmse_iter42_d5log200_v34'
source(file.path(root34,'evaluation.R'))
plan200 <- read.csv('../iterations/rmse_iter42_full200_v17/PLAN200.csv')
generator30 <- new.env(parent=globalenv())
sys.source('../inherited/table1_generator.R',envir=generator30)
json30<-function(x,f){tmp<-paste0(f,'.tmp');write_json(x,tmp,pretty=TRUE,auto_unbox=TRUE,digits=17,na='string');stopifnot(file.rename(tmp,f))}
sha30<-function(f)toupper(digest(file=f,algo='sha256'))
data30<-function(cfg,r){
 row<-plan200[cfg,,drop=FALSE];row$rep<-2000L+r;row$index<-(row$rep-1L)*27L+cfg;row$seed<-1511000000L+row$index
 conf<-acc_config(row);conf$version<-'codex_review_protocol_v1';old<-generator30$codex_generate(conf,as.integer(row$seed))
 target<-floor(2*conf$pz/5)+1L;seg<-findInterval(seq_len(conf$T),old$breaks)+1L
 before<-rep(c(-.5,1),length.out=length(old$breaks)+1L)[seg];after<-rep(c(.5,1),length.out=length(old$breaks)+1L)[seg]
 stopifnot(identical(as.numeric(old$truth[,target]),before));dat<-old;dat$truth[,target]<-after;dat$y<-old$y+old$X[,target]*(after-before);dat$configuration$version<-'major15acc_dgp_z2_half_one_v1';dat
}
fold30<-function(n,w){
 id<-((seq_len(n)-1L)%/%w)%%5L
 lapply(0:4,function(k){v<-which(id==k);list(train=setdiff(seq_len(n),v),validation=v)})
}
screen30<-function(y,X){
 n<-length(y);p<-ncol(X);ds<-seq.int(ceiling(2.5*log(n)),floor(5*log(n)));stopifnot(min(ds)>=1,max(ds)<p,min(ds)<=max(ds))
 ss<-lapply(c(1L,5L,10L),function(w){a<-which(((seq_len(n)-1L)%/%w)%%2L==0L);b<-setdiff(seq_len(n),a);sets<-lapply(ds,function(d)list(A=new_sics(y[a],X[a,,drop=FALSE],d)$selected,B=new_sics(y[b],X[b,,drop=FALSE],d)$selected));v<-vapply(seq_along(ds),function(j){d<-ds[j];(length(intersect(sets[[j]]$A,sets[[j]]$B))-d*d/p)/(d-d*d/p)},numeric(1));list(width=w,A=a,B=b,sets=sets,scores=v)})
 scores<-rowMeans(do.call(cbind,lapply(ss,`[[`,'scores')));j<-order(-scores,ds)[1L]
 list(d=ds[j],candidates=ds,scores=scores,selected=j,details=ss)
}
grid30<-function(n,p,d){
 # Same constant coefficient grid for every T, configuration and raw dataset.
 f<-expand.grid(ah=seq(5,22.5,.5),aM=seq(.10,.65,.05),a1=seq(2.5,13,1.5),KEEP.OUT.ATTRS=FALSE)
 data.frame(family='uniform_coefficients_v32',alpha=.2,beta1=.5,beta2=.5,ad=1,multiplier=1,ah=f$ah,aM=f$aM,a1=f$a1,a2=0)
}
pick30<-function(L,M,stage,pooled=L){
 good<-which(rowSums(is.finite(L)&L>=0)==ncol(L));if(!length(good))stop('NO_VALID_CV_CANDIDATE')
 if(stage==2L){s<-rowMeans(L);j<-good[order(s[good],M[good],good)[1L]]}else{
  s<-rep(Inf,nrow(L));for(jj in good){v<-L[jj,];m<-max(v);s[jj]<-if(m==0)0 else m*sqrt(mean((v/m)^2))}
  j<-good[order(s[good],rowMeans(pooled)[good],good)[1L]]
 };list(selected=j,eligible=good,scores=s)
}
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
# User-authorized conditional CV: full-sample prefix fixed; each regime selects its own a2.
segment_fit32<-function(y,X,selected,a2){
 pen<-a2*sqrt(length(y))
 vs<-new_delete(selected,function(g)new_ols(y,X[,g,drop=FALSE])$rss+length(g)*pen)
 fit<-new_ols(y,X[,vs$kept,drop=FALSE]);if(!isTRUE(fit$ok))stop('IC2_OLS_FAILED')
 list(selected=vs$kept,fit=fit,path=vs$path,penalty=pen)
}
predict32<-function(r,X)as.numeric(r$fit$intercept+X[,r$selected,drop=FALSE]%*%r$fit$beta)
regime_cv32<-function(y,X,prefix){
 candidates<-seq(.25,3,.25);pts<-c(1L,prefix$breaks,length(y)+1L);K<-length(pts)-1L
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
select30<-function(y,X){
 stopifnot(length(y)==nrow(X),all(is.finite(y)),all(is.finite(X)))
 d<-screen30(y,X);s2<-stage30(y,X,grid30(length(y),ncol(X),d$d),d$d,2L)
 prefix<-prefix42(y,X,s2$parameter,NULL);s3<-regime_cv32(y,X,prefix)
 list(data_sha=digest(list(y=y,X=X),algo='sha256'),screen=d,stage2=s2,stage3=s3,prefix=prefix,
      parameter=list(prefix=s2$parameter,a2_by_regime=s3$a2,breaks=prefix$breaks))
}
final32<-function(y,X,z){
 f<-z$prefix;pts<-c(1L,f$breaks,length(y)+1L)
 f$regimes<-lapply(seq_len(length(pts)-1L),function(s){ids<-seq.int(pts[s],pts[s+1L]-1L);segment_fit32(y[ids],X[ids,,drop=FALSE],f$screen,z$stage3$a2[s])})
 f$actual$ni<-diff(pts);f$actual$omega2<-vapply(f$regimes,`[[`,numeric(1),'penalty');f
}
auditstage2_32<-function(z,y,X,replay=FALSE){
 stopifnot(z$data_sha==digest(list(y=y,X=X),algo='sha256'));s<-z$screen;p<-ncol(X)
 scores<-vapply(seq_along(s$candidates),function(j){d<-s$candidates[j];mean(vapply(s$details,function(q)(length(intersect(q$sets[[j]]$A,q$sets[[j]]$B))-d^2/p)/(d-d^2/p),numeric(1)))},numeric(1))
 stopifnot(isTRUE(all.equal(scores,s$scores,tolerance=1e-12)),s$d==s$candidates[order(-scores,s$candidates)[1L]])
 if(replay)stopifnot(identical(screen30(y,X),s))
 for(stage in 2L){
  a<-z[[paste0('stage',stage)]];ll<-pp<-NULL
  for(cc in a$caches){
   if(stage==2L)g<-grid30(length(y),ncol(X),s$d)else{g<-z$stage2$parameter[rep(1,11),c('family','alpha','beta1','beta2','ad','multiplier','ah','aM','a1','a2')];g$a2<-c(.25,.4,.5,.75,1,1.25,1.5,1.75,2,2.5,3);g$family<-'unified_IC2_v31';rownames(g)<-NULL}
   expected<-penalty_domains42(g,length(y),ncol(X),s$d,fold30(length(y),cc$width));stopifnot(identical(expected,cc$plan))
   J<-nrow(cc$plan$grid);L<-P<-matrix(Inf,J,5)
   for(k in 1:5)for(j in seq_len(J)){
    q<-cc$details[[k]]$statistics[[j]];if(is.null(q))next
    stopifnot(all(q$counts>=0),sum(q$counts)==length(cc$plan$folds[[k]]$validation),all(is.finite(q$sse)),all(q$sse>=0))
    P[j,k]<-sum(q$sse)/sum(q$counts);L[j,k]<-if(stage==2L)P[j,k]else if(any(q$counts==0))Inf else mean(q$sse/q$counts)
   }
   stopifnot(isTRUE(all.equal(L,do.call(cbind,lapply(cc$details,`[[`,'loss')),tolerance=1e-12)),isTRUE(all.equal(P,do.call(cbind,lapply(cc$details,`[[`,'pooled')),tolerance=1e-12)))
   if(replay)for(k in 1:5){
    f<-cc$plan$folds[[k]];j<-a$choice$selected;t<-cc$plan$domains[[k+1]][j,];fit<-if(stage==2L)prefix42(y[f$train],X[f$train,,drop=FALSE],t,NULL)else acc_fit(y[f$train],X[f$train,,drop=FALSE],t,NULL)
    sq<-(y[f$validation]-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation))^2
    bp<-vapply(fit$breaks,function(b)mean(f$train[c(b-1,b)]),numeric(1));ids<-findInterval(f$validation,bp)+1L;counts<-tabulate(ids,nbins=length(fit$regimes));sse<-vapply(seq_along(fit$regimes),function(i)sum(sq[ids==i]),numeric(1));q<-cc$details[[k]]$statistics[[j]]
    stopifnot(identical(counts,q$counts),isTRUE(all.equal(sse,q$sse,tolerance=1e-12)))
   }
   ll<-cbind(ll,L);pp<-cbind(pp,P)
  }
  good<-which(apply(ll,1,function(v)all(is.finite(v)&v>=0)));stopifnot(length(good)>0)
  if(stage==2L){scores<-vapply(good,function(j)sum(ll[j,])/10,numeric(1));j<-good[order(scores,a$caches[[1]]$plan$domains[[1]]$M[good],good)[1]]}else{scores<-vapply(good,function(j){v<-ll[j,];m<-max(v);if(m==0)0 else sqrt(sum((v/m)^2)/5)*m},numeric(1));j<-good[order(scores,vapply(good,function(i)sum(pp[i,])/5,numeric(1)),good)[1]]}
  stopifnot(j==a$choice$selected,isTRUE(all.equal(a$loss,ll,tolerance=1e-12)),identical(a$parameter,a$caches[[1]]$plan$domains[[1]][j,,drop=FALSE]))
 }
 invisible(TRUE)
}
auditselection30<-function(z,y,X,replay=FALSE){
 auditstage2_32(z,y,X,replay)
 s<-z$stage3;stopifnot(identical(s$candidates,seq(.25,3,.25)),identical(s$breaks,z$prefix$breaks),identical(s$screen,z$prefix$screen))
 pts<-c(1L,s$breaks,length(y)+1L)
 for(i in seq_along(s$details)){
  a<-s$details[[i]];ids<-seq.int(pts[i],pts[i+1L]-1L)
  stopifnot(identical(a$ids,ids),identical(a$folds,fold30(length(ids),1L)))
  counts<-vapply(a$folds,function(f)length(f$validation),integer(1));stopifnot(identical(counts,a$counts),all(counts>0))
  losses<-a$sse/matrix(rep(counts,each=length(s$candidates)),nrow=length(s$candidates))
  good<-which(apply(losses,1,function(v)all(is.finite(v)&v>=0)));stopifnot(length(good)>0)
  scores<-vapply(good,function(j){v<-losses[j,];m<-max(v);if(m==0)0 else sqrt(sum((v/m)^2)/5)*m},numeric(1))
  j<-good[order(scores,rowMeans(losses)[good],good)[1L]]
  stopifnot(j==a$choice$selected,s$a2[i]==s$candidates[j],isTRUE(all.equal(losses,a$loss,tolerance=1e-12)))
  if(replay)for(k in 1:5)for(jj in seq_along(s$candidates)){
   tr<-ids[a$folds[[k]]$train];va<-ids[a$folds[[k]]$validation]
   # Independent original two-IC function on a single fixed regime: no break candidates.
   rr<-tryCatch(new_two_ic(y[tr],X[tr,,drop=FALSE],s$screen,integer(),0,function(ni)s$candidates[jj]*sqrt(ni))$regimes[[1]],error=function(e)NULL)
   value<-if(is.null(rr))Inf else sum((y[va]-(rr$fit$intercept+as.numeric(X[va,rr$selected,drop=FALSE]%*%rr$fit$beta)))^2)
   stopifnot(isTRUE(all.equal(value,a$sse[jj,k],tolerance=1e-10)))
  }
 }
 stopifnot(identical(z$parameter,list(prefix=z$stage2$parameter,a2_by_regime=s$a2,breaks=z$prefix$breaks)))
 if(replay){
  pp<-prefix42(y,X,z$stage2$parameter,NULL);stopifnot(identical(pp,z$prefix))
  ff<-final32(y,X,z)
  for(i in seq_along(ff$regimes)){
   ids<-seq.int(pts[i],pts[i+1L]-1L)
   ref<-new_two_ic(y[ids],X[ids,,drop=FALSE],s$screen,integer(),0,function(ni)s$a2[i]*sqrt(ni))$regimes[[1]]
   stopifnot(identical(ff$regimes[[i]],ref))
  }
 }
 invisible(TRUE)
}
source(file.path(root34,'major19.R'))
gate30<-function(a){if(!isTRUE(a$ok))return('SCIENTIFIC_FAILURE');h<-a$metric$HD100;if(is.na(h)||h<0)return('INVALID_HD');if(h==Inf)'HD_INF_EXCLUDED'else'ACCEPTED'}
allowed_failure<-function(q)isTRUE(!q$answer$ok)&&identical(q$gate,'SCIENTIFIC_FAILURE')&&identical(q$answer$error,'NO_VALID_CV_CANDIDATE')
files32<-function(cfg)sort(list.files(file.path(root34,'draws'),pattern=sprintf('^cfg%02d_raw[0-9]+[.]rds$',cfg),full.names=TRUE))
load32<-function(cfg){
 fs<-files32(cfg);qs<-lapply(fs,read42)
 if(length(qs))stopifnot(identical(vapply(qs,function(q)as.integer(q$replicate),integer(1)),seq_along(qs)))
 qs
}

run30<-function(cfg,target=200L){
 stopifnot(length(files32(cfg))==0L)
 draws<-list();accepted<-integer()
 start<-as.numeric(Sys.time())
 repeat{
  if(length(accepted)>=target)break
  r<-length(draws)+1L;dat<-data30(cfg,r);key<-sprintf('cfg%02d_raw%04d',cfg,r)
  z<-tryCatch(select30(dat$y,dat$X),error=function(e)list(failed=TRUE,error=conditionMessage(e)))
  atomic42(file.path(root34,'cv',paste0(key,'.rds')),z)
  a<-if(isTRUE(z$failed))list(ok=FALSE,error=z$error)else tryCatch({
   f<-final32(dat$y,dat$X,z);list(ok=TRUE,fit=f,metric=acc_metrics(list(ok=TRUE,fit=f),dat),major19=major19_metrics(f,dat))
  },error=function(e)list(ok=FALSE,error=conditionMessage(e)))
  gate<-gate30(a)
  q<-list(replicate=r,global_replicate=2000L+r,seed=dat$seed,data_sha=digest(dat,algo='sha256'),
   parameter=if(!isTRUE(z$failed))z$parameter else NULL,answer=a,gate=gate,
   cv_sha=sha30(file.path(root34,'cv',paste0(key,'.rds'))))
  atomic42(file.path(root34,'draws',paste0(key,'.rds')),q);draws[[r]]<-q
  if(gate=='ACCEPTED')accepted<-c(accepted,r)
  if(!gate%in%c('ACCEPTED','HD_INF_EXCLUDED')&&!allowed_failure(q))stop(paste(gate,a$error))
  json30(list(configuration=cfg,T=length(dat$y),computed=length(accepted),raw_attempts=r,rejected=r-length(accepted),
   scientific_failures=sum(vapply(draws,allowed_failure,logical(1))),
   InfHD=sum(vapply(draws,function(z)z$gate=='HD_INF_EXCLUDED',logical(1))),
   elapsed=as.numeric(Sys.time())-start,time=as.numeric(Sys.time())),
   file.path(root34,'progress',sprintf('cfg%02d.json',cfg)))
 }
 atomic42(file.path(root34,'results',sprintf('cfg%02d.rds',cfg)),list(configuration=cfg,N=target,
  raw_attempts=length(draws),accepted=accepted,original_source_hashes=wb_hashes()))
}
audit30<-function(cfg,target=200L){
 draws<-load32(cfg);accepted<-integer();hashes<-vector('list',length(draws));failures<-list()
 for(r in seq_along(draws)){
  q<-draws[[r]];key<-sprintf('cfg%02d_raw%04d',cfg,r);df<-file.path(root34,'draws',paste0(key,'.rds'))
  cf<-file.path(root34,'cv',paste0(key,'.rds'));z<-read42(cf);dat<-data30(cfg,r)
  stopifnot(q$cv_sha==sha30(cf),q$seed==dat$seed,q$data_sha==digest(dat,algo='sha256'),q$global_replicate==2000L+r)
  hashes[[r]]<-list(raw=r,draw_sha=sha30(df),cv_sha=sha30(cf))
  if(allowed_failure(q)){
   stopifnot(isTRUE(z$failed),identical(z$error,q$answer$error),is.null(q$parameter))
   failures[[length(failures)+1L]]<-list(raw=r,seed=q$seed,error=q$answer$error);next
  }
  stopifnot(isTRUE(q$answer$ok),identical(q$parameter,z$parameter))
  replay<-r%in%unique(c(1L,100L,200L,length(draws)))
  auditselection30(z,dat$y,dat$X,replay)
  audit_major19(q$answer$fit,dat,q$answer$major19);m<-metric200_independent(q$answer$fit,dat);v<-q$answer$metric
  stopifnot(m$CR==v$CR,m$PCE==v$PCE,m$HD100==v$HD100,
   isTRUE(all.equal(m$RMSE,v$coefficient_rmse,tolerance=1e-12)))
  if(replay||is.infinite(m$HD100))stopifnot(identical(final32(dat$y,dat$X,z),q$answer$fit))
  gate<-if(is.infinite(m$HD100))'HD_INF_EXCLUDED'else'ACCEPTED'
  stopifnot(q$gate==gate);if(gate=='ACCEPTED')accepted<-c(accepted,r)
 }
 stopifnot(length(accepted)==target,tail(accepted,1L)==length(draws))
 rf<-file.path(root34,'results',sprintf('cfg%02d.rds',cfg))
 if(file.exists(rf)){
  result<-read42(rf);stopifnot(identical(as.integer(result$accepted),as.integer(accepted)),result$N==target,
   identical(result$original_source_hashes,wb_hashes()))
 }
 obj<-list(configuration=cfg,draws=draws,parameter=list(mode='v34_v32_d5log_CV'))
 row<-summarize200(obj,accepted);row$audit_passed<-TRUE;raw<-summarize200(obj)
 json30(list(passed=TRUE,configuration=cfg,raw_attempts=length(draws),rejected=length(draws)-target,row=row,raw_row=raw,
  scientific_failures=length(failures),failure_records=failures,InfHD=raw$InfHD,
  major19=major19_summary(draws),major19_accepted=major19_summary(draws[accepted]),
  accepted=accepted,hashes=hashes,result_sha=if(file.exists(rf))sha30(rf)else NULL,
  original_source_hashes=wb_hashes(),conditioning='successful CV and finite HD; all raw preserved'),
  file.path(root34,'summaries',sprintf('cfg%02d.json',cfg)))
}
