args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);jobfile<-args[2];suppressPackageStartupMessages(library(jsonlite));j<-fromJSON(jobfile,simplifyVector=FALSE);INTERCEPT<-isTRUE(j$intercept);source(file.path(root,'calendar_core.R'));source(file.path(root,'tx_calendar_core.R'));data<-read_calendar(file.path(root,'calendar_interpolated.csv'));pair<-make_pairs(data,j$target,as.integer(j$h));assert_information_set(pair)
stopifnot(pair$training_pairs==as.integer(j$n_train),pair$train_response_cutoff==j$train_response_cutoff,pair$test_feature==j$test_feature)
warning_list<-character();start<-proc.time()[3]
a<-tryCatch(withCallingHandlers(if(j$method=='MS')run_ms(pair,as.integer(j$seed))else run_tx(pair,as.integer(j$seed),NULL),warning=function(w){warning_list<<-c(warning_list,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)list(status='failed_retained',reason=conditionMessage(e)))
# Derive final support and independently reconstruct from original paired data.
if(identical(a$status,'computed')){
 rows<-if(j$method=='TX')a$regime$indices else seq_len(nrow(pair$x));xx<-pair$x[rows,a$support,drop=FALSE];yy<-pair$y[rows];xt<-as.numeric(pair$xp[a$support]);D<-if(INTERCEPT)cbind(1,xx)else xx;dt<-if(INTERCEPT)c(1,xt)else xt
 if(!ncol(D))replay<-0 else{fit<-lm.fit(D,yy);if(anyNA(fit$coefficients))stop('audit_lm_rank');replay<-sum(dt*fit$coefficients)}
 stopifnot(abs(replay-a$prediction)<1e-8)
}
summary<-list(method=j$method,intercept=INTERCEPT,rolling_origin=j$rolling_origin,h=as.integer(j$h),target=j$target,prediction=a$prediction,actual=pair$actual,status=a$status,reason=a$reason,seed=as.integer(j$seed),training_pairs=nrow(pair$x),support_names=a$support_names,breaks=if(j$method=='TX')a$agl$breaks else NULL,verification_error=a$verification_error,elapsed_seconds=proc.time()[3]-start,warnings=unique(warning_list),train_response_cutoff=pair$train_response_cutoff,test_feature=pair$test_feature)
out<-file.path(root,'results',j$id);dir.create(out,recursive=TRUE,showWarnings=FALSE);saveRDS(list(job=j,answer=a,pair_hash=digest::digest(list(x=pair$x,y=pair$y,xp=pair$xp),algo='sha256')),file.path(out,'fit.rds'));write_json(summary,file.path(out,'result.json'),auto_unbox=TRUE,null='null',na='null',digits=NA,pretty=TRUE)
