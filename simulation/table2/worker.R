args<-commandArgs(TRUE);base<-args[1];source(file.path(base,'joint_core.R'));library(digest)

id<-as.integer(args[2]);jobs<-fromJSON(file.path(base,'JOBS.json'),simplifyVector=FALSE);j<-jobs[[id]];stopifnot(j$id==id)
out<-file.path(base,'results');dir.create(out,showWarnings=FALSE);dest<-file.path(out,sprintf('job_%05d.json',id));stopifnot(!file.exists(dest));st<-Sys.time();phase<-'input identity'
input_verified<-FALSE
ans<-tryCatch({
 ff<-j$input;stopifnot(digest(file=ff,algo='sha256')==j$file_sha);dat<-readRDS(ff)$data;stopifnot(digest(dat,algo='sha256')==j$data_sha,dat$seed==j$seed,length(dat$breaks)==j$truth_count)
 input_verified<-TRUE
 phase<-'current joint fit';a<-fit_A(dat);f<-a$fit;T<-length(dat$y);p<-ncol(dat$X);bp<-sort(f$breaks);pt<-c(1L,bp,T+1L);pred<-matrix(0,T,p)
 for(k in seq_along(f$regimes)){r<-f$regimes[[k]];if(length(r$selected))pred[pt[k]:(pt[k+1L]-1L),r$selected]<-matrix(rep(r$fit$beta,each=pt[k+1L]-pt[k]),nrow=pt[k+1L]-pt[k])}
 h<-if(!length(bp)&&!length(dat$breaks))0 else if(!length(bp)||!length(dat$breaks))Inf else max(vapply(bp,function(x)min(abs(x-dat$breaks)),numeric(1)),vapply(dat$breaks,function(x)min(abs(x-bp)),numeric(1)))
 full<-file.path(out,sprintf('full_%05d.rds',id));stopifnot(!file.exists(full));saveRDS(list(job=j,data=dat,result=a),paste0(full,'.tmp'));stopifnot(file.rename(paste0(full,'.tmp'),full))
 list(ok=TRUE,input_sha=j$data_sha,input_verified=TRUE,job=j,breaks=bp,PCE=as.integer(length(bp)==length(dat$breaks)),HD100=100*h/T,HD_infinite=!is.finite(h),full_MSE=mean(rowSums((pred-dat$truth)^2)),full_sha=digest(file=full,algo='sha256'))
},error=function(e)list(ok=FALSE,job=j,input_verified=input_verified,input_sha=if(input_verified)j$data_sha else NULL,phase=phase,error=conditionMessage(e)))
ans$elapsed<-as.numeric(difftime(Sys.time(),st,units='secs'));write_json(ans,paste0(dest,'.tmp'),auto_unbox=TRUE,digits=17,pretty=TRUE,na='null');stopifnot(file.rename(paste0(dest,'.tmp'),dest));cat(id,ans$ok,'\n');if(!ans$ok)quit(status=1)
