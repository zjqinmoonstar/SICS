source(file.path(Sys.getenv('R06_ROOT'),'load_r06.R'))
library(glmnet)
cfgs<-read.csv(file.path(root,'reference/legacy44_CONFIGURATIONS.csv'))
generator30<-list(codex_config=codex_config,codex_generate=codex_generate)
for(e in parse(file.path(root,'reference/legacy44_common.R')))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('data_study')))eval(e)
validation_mode<-FALSE
for(e in parse(file.path(root,'reference/MS_empirical.R')))if(is.call(e)&&as.character(e[[1]])%in%c('<-','=')&&identical(e[[2]],as.name('foldid_vec')))eval(e)
json_atomic<-function(f,x){stopifnot(!file.exists(f));tmp<-paste0(f,'.',Sys.getpid(),'.tmp');write_json(x,tmp,auto_unbox=TRUE,digits=17,pretty=TRUE,na='null',null='null');stopifnot(file.rename(tmp,f))}
rds_atomic<-function(f,x){stopifnot(!file.exists(f));tmp<-paste0(f,'.',Sys.getpid(),'.tmp');saveRDS(list(payload=x,sha256=digest(x,algo='sha256')),tmp,compress='gzip');stopifnot(file.rename(tmp,f))}
select44<-function(y,X){s<-screen30(y,X);g<-new_sics(y,X,s$d)$selected;prefix<-list(screen=g,breaks=integer(),actual=list());s3<-reference_cv(y,X,prefix);list(data_sha=digest(list(y=y,X=X),algo='sha256'),screen=s,prefix=prefix,stage3=s3,parameter=list(d=s$d,a2_by_regime=s3$a2,breaks=integer()))}
metrics44<-function(beta,selected,truth){stopifnot(length(beta)==length(truth));G<-which(truth!=0);list(SSE=sum((beta-truth)^2),selected_error=sqrt(sum((beta[selected]-truth[selected])^2)),recall=mean(G%in%selected),FP=length(setdiff(selected,G)),FN=length(setdiff(G,selected)),size=length(selected),exact=as.integer(setequal(G,selected)))}
ms_fit<-function(y,X,intercept=TRUE,preflight=FALSE){
 folds<-foldid_vec(nrow(X),10);warn<-character()
 fit<-withCallingHandlers(cv.glmnet(X,y,foldid=folds,standardize=TRUE,intercept=intercept,penalty.factor=rep(1,ncol(X)),keep=TRUE,parallel=FALSE),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')})
 stopifnot(fit$glmnet.fit$jerr==0L,all(is.finite(fit$cvm)),is.finite(fit$lambda.min))
 beta<-as.vector(coef(fit,s=fit$lambda.min));stopifnot(length(beta)==ncol(X)+1L,all(is.finite(beta)))
 list(beta=beta[-1],intercept=beta[1],selected=which(beta[-1]!=0),cv=fit,foldid=folds,warnings=warn)
}
audit44<-function(q,dat,replay=FALSE){
 stopifnot(q$data_sha==digest(dat,algo='sha256'),q$input_sha==digest(list(y=dat$y,X=dat$X),algo='sha256'))
 for(m in names(q$methods)){a<-q$methods[[m]];if(!a$ok)next;stopifnot(isTRUE(all.equal(a$metric,metrics44(a$beta,a$selected,dat$truth[1,]),tolerance=1e-12)))
  if(m=='Ours_R06'){
   z<-a$selection;s<-z$screen;p<-ncol(dat$X);ds<-seq.int(ceiling(2.5*log(length(dat$y))),floor(5*log(length(dat$y))));stopifnot(identical(ds,s$candidates),max(ds)<p)
   scores<-vapply(seq_along(ds),function(j){d<-ds[j];mean(vapply(s$details,function(x)(length(intersect(x$sets[[j]]$A,x$sets[[j]]$B))-d*d/p)/(d-d*d/p),numeric(1)))},numeric(1))
   stopifnot(isTRUE(all.equal(scores,s$scores,tolerance=1e-12)),s$d==ds[order(-scores,ds)[1]])
   cv<-z$stage3;stopifnot(identical(cv$candidates,candidates_new));a3<-cv$details[[1]];fs<-fold30(length(dat$y),1L);stopifnot(identical(fs,a3$folds));L<-sweep(a3$sse,2,vapply(fs,function(f)length(f$validation),integer(1)),'/');good<-which(apply(L,1,function(v)all(is.finite(v)&v>=0)));scores3<-vapply(good,function(j)sqrt(mean(L[j,]^2)),numeric(1));j<-good[order(scores3,rowMeans(L)[good],good)[1]];stopifnot(j==a3$choice$selected,cv$a2==candidates_new[j])
   if(replay){stopifnot(identical(screen30(dat$y,dat$X),s),identical(reference_cv(dat$y,dat$X,z$prefix),cv));ref<-new_two_ic(dat$y,dat$X,z$prefix$screen,integer(),0,function(n)cv$a2*sqrt(n))$regimes[[1]];stopifnot(identical(ref,a$fit$regimes[[1]]));refols<-lm.fit(cbind(1,dat$X[,a$selected,drop=FALSE]),dat$y);stopifnot(max(abs(as.numeric(refols$coefficients)-c(a$intercept,a$beta[a$selected])))<1e-8)}
  }else{
   fit<-a$cv;stopifnot(identical(a$foldid,foldid_vec(nrow(dat$X),10)),fit$glmnet.fit$jerr==0L,fit$lambda.min==max(fit$lambda[fit$cvm<=min(fit$cvm)]));b<-as.vector(coef(fit,s=fit$lambda.min));stopifnot(identical(b[-1],a$beta),identical(which(b[-1]!=0),a$selected))
   M<-sweep(fit$fit.preval,1,dat$y,'-')^2;expected<-colMeans(M);stopifnot(isTRUE(all.equal(as.numeric(expected),as.numeric(fit$cvm),tolerance=1e-9)))
   if(replay){
    # Compare identical explicit lambda paths; production retains author automatic path unchanged.
    if(m=='MS_Slasso_intercept'){mu<-colMeans(dat$X);sc<-sqrt(colMeans(sweep(dat$X,2,mu,'-')^2));Z<-sweep(sweep(dat$X,2,mu,'-'),2,sc,'/');ref<-glmnet(Z,dat$y,lambda=fit$lambda,standardize=FALSE,intercept=TRUE);rawref<-glmnet(dat$X,dat$y,lambda=fit$lambda,standardize=TRUE,intercept=TRUE);b2<-as.vector(coef(ref,s=fit$lambda.min));b1<-as.vector(coef(rawref,s=fit$lambda.min));mapped<-c(b2[1]-sum(mu*b2[-1]/sc),b2[-1]/sc);stopifnot(ref$jerr==0L,rawref$jerr==0L,max(abs(mapped-b1))<1e-5);cat('STANDARDIZATION_SAME_EXPLICIT_PATH_MAX_DIFF',max(abs(mapped-b1)),'AUTOMATIC_VS_EXPLICIT_PATH_DIAGNOSTIC',max(abs(b1[-1]-a$beta)),'\n')}
   }
  }
 }
 TRUE
}
one44<-function(task,validation=FALSE){
 cfg<-31L+(task-1L)%%27L;raw<-1L+(task-1L)%/%27L;dat<-data_study(cfg,raw,validation);st<-proc.time()[3];out<-list();truth<-dat$truth[1,]
 for(m in c('Ours_R06','MS_Slasso_intercept','MS_no_intercept_sensitivity')){
  out[[m]]<-tryCatch({
   if(m=='Ours_R06'){z<-select44(dat$y,dat$X);f<-final32(dat$y,dat$X,z);r<-f$regimes[[1]];b<-numeric(ncol(dat$X));b[r$selected]<-r$fit$beta;a<-list(beta=b,intercept=r$fit$intercept,selected=r$selected,selection=z,fit=f)}else a<-ms_fit(dat$y,dat$X,m=='MS_Slasso_intercept',validation)
   a$ok<-TRUE;a$metric<-metrics44(a$beta,a$selected,truth);a
  },error=function(e)list(ok=FALSE,error=conditionMessage(e)))
 }
 q<-list(task=task,configuration=cfg,raw=raw,seed=dat$seed,validation=validation,T=length(dat$y),jp=cfgs$jp[cfg],b0=cfgs$b0[cfg],data_sha=digest(dat,algo='sha256'),input_sha=digest(list(y=dat$y,X=dat$X),algo='sha256'),truth=truth,methods=out,elapsed=unname(proc.time()[3]-st),time=as.numeric(Sys.time()))
 audit44(q,dat,validation);q
}
commit44<-function(q,folder){
 name<-sprintf('task%05d',q$task);f<-file.path(root,folder,paste0(name,'.rds'));rds_atomic(f,q)
 summary<-q[c('task','configuration','raw','seed','validation','T','jp','b0','data_sha','input_sha','elapsed','time')];summary$methods<-lapply(q$methods,function(a)if(a$ok)list(ok=TRUE,metric=a$metric,selected=a$selected,beta=a$beta,intercept=a$intercept)else a);summary$rds_sha256<-digest(file=f,algo='sha256');summary$source_sha<-Sys.getenv('SOURCE_SHA');json_atomic(file.path(root,folder,paste0(name,'.json')),summary)
}
args<-commandArgs(TRUE)
if(args[1]=='preflight'){
 task<-as.integer(args[2]);q<-one44(task,TRUE);commit44(q,'preflight');stopifnot(all(vapply(q$methods,`[[`,logical(1),'ok')))
}else if(args[1]=='worker'){
 s<-as.integer(args[2]);deadline<-as.numeric(Sys.getenv('DEADLINE_EPOCH'));estimate<-as.numeric(Sys.getenv('SAMPLE_GUARD_SECONDS','600'));done<-0L
 for(task in seq.int(s,5400L,32L)){
  if(as.numeric(Sys.time())+estimate>=deadline)break
  if(file.exists(file.path(root,'STOP_SUBMIT')))break
  # Storage pause is controlled by the supervisor before the next sample.
  q<-one44(task,FALSE);commit44(q,'records');done<-done+1L
  f<-file.path(root,'progress',sprintf('worker%02d.json',s));tmp<-paste0(f,'.tmp');write_json(list(worker=s,done=done,last_task=task,time=as.numeric(Sys.time())),tmp,auto_unbox=TRUE);stopifnot(file.rename(tmp,f))
 }
}else if(args[1]=='audit'){
 s<-as.integer(args[2]);rows<-list()
 for(task in seq.int(s,5400L,32L)){
  f<-file.path(root,'records',sprintf('task%05d.rds',task));if(!file.exists(f))next;e<-readRDS(f);stopifnot(identical(e$sha256,digest(e$payload,algo='sha256')));q<-e$payload;dat<-data_study(q$configuration,q$raw,FALSE);audit44(q,dat,FALSE)
  j<-fromJSON(sub('rds$','json',f),simplifyVector=FALSE);stopifnot(j$rds_sha256==digest(file=f,algo='sha256'));rows[[length(rows)+1L]]<-list(task=task,rds_sha=j$rds_sha256,json_sha=digest(file=sub('rds$','json',f),algo='sha256'))
 }
 json_atomic(file.path(root,'audit',sprintf('shard%02d.json',s)),list(passed=TRUE,rows=rows))
}else stop('Unknown mode')
