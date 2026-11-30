
source('../iterations/rmse_iter42_d5log200_v34/common.R')
P<-'/root/autodl-tmp/Major15acc_westc893/iterations/rmse_v34_overnight_r06_20261024'
candidates_new<-c(1.75,1.8,1.85,1.9,1.95,2.0,2.05,2.1,2.15,2.2,2.25,2.3)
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
restrict_cv<-function(cv,dat,reference=FALSE){
 aa<-numeric(length(cv$stage3$a2));choices<-list();ix<-match(round(candidates_new,8),round(cv$stage3$candidates,8));pts<-c(1L,cv$prefix$breaks,length(dat$y)+1L)
 for(s in seq_along(aa)){
  a<-cv$stage3$details[[s]];ids<-seq.int(pts[s],pts[s+1L]-1L);fs<-a$folds
  stopifnot(identical(ids,a$ids),identical(fs,fold30(length(ids),1L)))
  SSE<-matrix(Inf,length(candidates_new),5);errors<-matrix('',length(candidates_new),5);counts<-a$counts
  shared<-which(!is.na(ix));SSE[shared,]<-a$sse[ix[shared],,drop=FALSE]
  errors[shared,]<-a$errors[ix[shared],,drop=FALSE]
  for(k in 1:5)for(j in which(is.na(ix)))tryCatch({
   tr<-ids[fs[[k]]$train];va<-ids[fs[[k]]$validation]
   fit<-segment_fit32(dat$y[tr],dat$X[tr,,drop=FALSE],cv$prefix$screen,candidates_new[j])
   sq<-(dat$y[va]-predict32(fit,dat$X[va,,drop=FALSE]))^2
   if(any(!is.finite(sq))||!is.finite(sum(sq)))stop('INVALID_IC2_VALIDATION')
   SSE[j,k]<-sum(sq)
  },error=function(e){errors[j,k]<<-conditionMessage(e)})
  L<-sweep(SSE,2,counts,'/');cc<-pick30(L,rep(1L,length(candidates_new)),3L,L)
  good<-which(apply(L,1,function(v)all(is.finite(v)&v>=0)));stopifnot(length(good)>0)
  score<-vapply(good,function(j)sqrt(mean(L[j,]^2)),numeric(1));jj<-good[order(score,rowMeans(L)[good],good)[1]]
  stopifnot(jj==cc$selected);aa[s]<-candidates_new[jj]
  stopifnot(isTRUE(all.equal(L[shared,,drop=FALSE],a$loss[ix[shared],,drop=FALSE],tolerance=1e-12)))
  choices[[s]]<-list(index=jj,score=cc$scores[jj],loss=L[jj,],old_a2=cv$stage3$a2[s],new_a2=aa[s],all_loss=L,all_sse=SSE,counts=counts,errors=errors,shared_indices=shared)
 }
 if(reference){
  ref<-reference_cv(dat$y,dat$X,cv$prefix);stopifnot(identical(aa,ref$a2))
  for(s in seq_along(aa))stopifnot(isTRUE(all.equal(choices[[s]]$all_sse,ref$details[[s]]$sse,tolerance=1e-12)))
 }
 list(a2=aa,choices=choices)
}
process_one<-function(cfg,raw,reference=FALSE){
 key<-sprintf('cfg%02d_raw%04d.rds',cfg,raw);df<-file.path(root34,'draws',key);cf<-file.path(root34,'cv',key)
 q<-read42(df);cv<-read42(cf);dh<-sha30(df);ch<-sha30(cf);stopifnot(q$cv_sha==ch)
 if(!isTRUE(q$answer$ok)){
  stopifnot(allowed_failure(q));return(list(configuration=cfg,raw=raw,seed=q$seed,baseline_gate=q$gate,old_draw_sha=dh,old_cv_sha=ch,answer=q$answer,new_failure=FALSE))
 }
 stopifnot(identical(q$parameter,cv$parameter));dat<-data30(cfg,raw);stopifnot(q$data_sha==digest(dat,algo='sha256'),dat$seed==q$seed,cv$data_sha==digest(list(y=dat$y,X=dat$X),algo='sha256'))
 sel<-restrict_cv(cv,dat,reference);fit<-q$answer$fit;oldfit<-fit;pts<-c(1L,fit$breaks,length(dat$y)+1L);changed<-which(sel$a2!=cv$stage3$a2)
 for(s in changed){ids<-seq.int(pts[s],pts[s+1L]-1L);fit$regimes[[s]]<-segment_fit32(dat$y[ids],dat$X[ids,,drop=FALSE],fit$screen,sel$a2[s])}
 fit$actual$omega2<-vapply(fit$regimes,`[[`,numeric(1),'penalty')
 stopifnot(identical(fit$breaks,oldfit$breaks),identical(fit$screen,oldfit$screen),isTRUE(all.equal(as.numeric(fit$actual$omega2),as.numeric(sel$a2*sqrt(diff(pts))),tolerance=1e-12)))
 if(reference)for(s in seq_along(fit$regimes)){
  ids<-seq.int(pts[s],pts[s+1L]-1L)
  ref<-new_two_ic(dat$y[ids],dat$X[ids,,drop=FALSE],fit$screen,integer(),0,function(ni)sel$a2[s]*sqrt(ni))$regimes[[1]]
  stopifnot(identical(ref,fit$regimes[[s]]))
 }
 major<-major19_metrics(fit,dat);audit_major19(fit,dat,major)
 met<-acc_metrics(list(ok=TRUE,fit=fit),dat);ind<-metric200_independent(fit,dat)
 stopifnot(met$CR==ind$CR,met$PCE==ind$PCE,met$HD100==ind$HD100,isTRUE(all.equal(met$coefficient_rmse,ind$RMSE,tolerance=1e-10)))
 stopifnot(met$PCE==q$answer$metric$PCE,met$HD100==q$answer$metric$HD100,met$CR==q$answer$metric$CR)
 U<-sort(unique(unlist(lapply(fit$regimes,`[[`,'selected'))));G<-which(colSums(dat$truth!=0)>0)
 unions<-c(size=length(U),FP=length(setdiff(U,G)),FDP=length(setdiff(U,G))/max(1,length(U)),exact=as.numeric(setequal(U,G)),inclusion=as.numeric(all(G%in%U)),recall=mean(G%in%U))
 stopifnot(dh==sha30(df),ch==sha30(cf))
 list(configuration=cfg,raw=raw,seed=q$seed,baseline_gate=q$gate,old_draw_sha=dh,old_cv_sha=ch,data_sha=q$data_sha,old_a2=cv$stage3$a2,new_a2=sel$a2,choices=sel$choices,changed_regimes=changed,regime_count=length(fit$regimes),answer=list(ok=TRUE,fit=fit,metric=met,major19=major,union=unions),new_failure=FALSE)
}
args<-commandArgs(TRUE);mode<-args[1]
if(mode=='preflight'){
 tt<-Sys.time();checks<-list()
 for(cfg in c(1L,3L,12L,19L,21L,27L)){
  r<-read42(file.path(root34,'results',sprintf('cfg%02d.rds',cfg)))$accepted[1L]
  q<-process_one(cfg,r,TRUE);checks[[length(checks)+1L]]<-list(configuration=cfg,raw=r,changed_regimes=q$changed_regimes)
 }
 json30(list(passed=TRUE,checks=checks,elapsed=as.numeric(difftime(Sys.time(),tt,units='secs')),original_two_IC_equal=TRUE,independent_OLS_metrics_equal=TRUE),file.path(P,'PREFLIGHT.json'))
}else if(mode=='run'){
 cfg<-as.integer(args[2]);tt<-Sys.time();fs<-files32(cfg);N<-length(fs);qs<-vector('list',N);ep<-file.path(P,'evidence',sprintf('cfg%02d.jsonl',cfg));stopifnot(!file.exists(ep));ev<-file(ep,'w');changed_n<-0L
 for(raw in seq_len(N)){
  q<-process_one(cfg,raw,raw%in%c(1L,N));qs[[raw]]<-q
  atomic42(file.path(P,'draws',sprintf('cfg%02d_raw%04d.rds',cfg,raw)),q)
  a<-q$answer;z<-q;z$answer<-NULL
  if(isTRUE(a$ok)){
   changed_n<-changed_n+length(q$changed_regimes)
   z$ok<-TRUE;z$major19<-as.list(a$major19);z$union<-as.list(a$union);z$legacy<-a$metric
   z$fit<-list(breaks=a$fit$breaks,screen=a$fit$screen,regimes=lapply(a$fit$regimes,function(r)list(selected=r$selected,beta=r$fit$beta)))
  }else{z$ok<-FALSE;z$error<-a$error}
  writeLines(toJSON(z,auto_unbox=TRUE,digits=17,na='string',null='null'),ev)
  if(raw%%5L==0L||raw==N)json30(list(configuration=cfg,processed=raw,target=N,changed_regimes=changed_n,elapsed=as.numeric(difftime(Sys.time(),tt,units='secs')),time=as.numeric(Sys.time())),file.path(P,'progress',sprintf('cfg%02d.json',cfg)))
 }
 close(ev);accepted<-which(vapply(qs,function(q)q$baseline_gate=='ACCEPTED',logical(1)));stopifnot(length(accepted)==200)
 json30(list(configuration=cfg,passed=TRUE,raw=N,returned=sum(vapply(qs,function(q)isTRUE(q$answer$ok),logical(1))),accepted=length(accepted),changed_regimes=changed_n,all_raw=major19_summary(qs),accepted_only=major19_summary(qs[accepted]),evidence_sha=sha30(file.path(P,'evidence',sprintf('cfg%02d.jsonl',cfg)))),file.path(P,'summaries',sprintf('cfg%02d.json',cfg)))
}else stop('Unknown mode')
