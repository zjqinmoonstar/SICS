# Usage after explicit parent host/quota approval only: Rscript production_worker.R ROOT CANDIDATE_ID ATTEMPT_TOKEN
# Requires PRODUCTION_AUTHORIZATION.json; none is supplied with this preparation packet.
args<-commandArgs(TRUE);stopifnot(length(args)==3L);root<-normalizePath(args[1],winslash='/',mustWork=TRUE);id<-args[2];attempt_token<-args[3]
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
library(jsonlite);library(digest)
authfile<-file.path(root,'PRODUCTION_AUTHORIZATION.json')
if(!file.exists(authfile))stop('NO_PRODUCTION_AUTHORIZATION_NO_FIT_STARTED')
auth<-fromJSON(authfile,simplifyVector=FALSE)
stopifnot(isTRUE(auth$approved),auth$jobs_sha256==digest(file=file.path(root,'JOBS.json'),algo='sha256'),auth$max_single_thread_workers<=32L,Sys.info()[['nodename']]==auth$host_nodename)
stopifnot(Sys.time()<as.POSIXct(auth$expires_utc,tz='UTC',format='%Y-%m-%dT%H:%M:%SZ'))
build<-fromJSON(file.path(root,'ADAPTER_BUILD.json'),simplifyVector=FALSE)
for(n in names(build$source_hashes))stopifnot(digest(file=file.path(root,n),algo='sha256')==build$source_hashes[[n]])
freeze<-fromJSON(file.path(root,'RUN_CODE_SHA256.json'),simplifyVector=FALSE)
for(n in names(freeze))stopifnot(digest(file=file.path(root,n),algo='sha256')==freeze[[n]])
jobs<-fromJSON(file.path(root,'JOBS.json'),simplifyVector=FALSE);found<-Filter(function(j)j$candidate_id==id,jobs);stopifnot(length(found)==1L);j<-found[[1L]]
out<-file.path(root,'results');dir.create(out,showWarnings=FALSE)
dest<-file.path(out,paste0(id,'.json'));full<-file.path(out,paste0(id,'.rds'));stopifnot(!file.exists(dest),!file.exists(full))
intent<-fromJSON(file.path(root,'intents',paste0(id,'.json')),simplifyVector=FALSE)
stopifnot(intent$candidate_id==id,intent$attempt_token==attempt_token)
dir.create(file.path(root,'worker_started'),showWarnings=FALSE)
stopifnot(dir.create(file.path(root,'worker_started',id),showWarnings=FALSE))
source(file.path(root,'adapter_engine.R'));source(file.path(root,'independent_audit.R'))
started<-Sys.time();phase<-'input';a<-NULL;dat<-NULL;e<-NULL
ans<-tryCatch({
 inp<-j$input;input_path<-if(is.null(inp$packet_relative))inp$path else file.path(root,inp$packet_relative)
 stopifnot(digest(file=input_path,algo='sha256')==inp$file_sha256)
 z<-readRDS(input_path);dat<-z[[inp$source_field]]
 ih<-if(inp$source_field=='payload')digest(dat,algo='sha256')else digest(list(dat$y,dat$X,dat$truth),algo='sha256')
 expected<-if(inp$source_field=='payload')inp$payload_sha256 else inp$scientific_input_sha256
 stopifnot(ih==expected,dat$rep==j$rep,!isTRUE(dat$development),ncol(dat$X)==inp$p,length(dat$y)==inp$T)
 same_int(dat$breaks,unlist(inp$truth_breaks));same_int(which(colSums(abs(dat$truth))>0),unlist(inp$support_union))
 if(j$config$design%in%c('A','B','AB')){same_int(dat$rng_state,unlist(inp$rng_state));stopifnot(dat$design==j$config$design)}else stopifnot(dat$seed==inp$seed)
 phase<-'load isolated engine';e<-load_engine(root,j$config,dat)
 if(j$config$ratio=='conditional_final'){
  phase<-'verified upstream dependency';dependency<-file.path(out,paste0(j$config$dependency,'.rds'));receipt<-fromJSON(file.path(out,paste0(j$config$dependency,'.json')))
  stopifnot(isTRUE(receipt$ok),digest(file=dependency,algo='sha256')==receipt$full_sha256)
  prior<-readRDS(dependency);stopifnot(prior$input_digest==ih,prior$job$arm=='M18_S_JOINT',identical(prior$source_hashes,build$source_hashes))
  phase<-'conditional final-ratio companion';a<-derive_no_final_ratio(e,dat,prior$result)
 }else{
  phase<-'fit declared current joint arm';a<-e$fit_A(dat[c('y','X')])
 }
 fit_trace<-e$path_audit
 if(j$config$screen!='sics')for(p in fit_trace)same_int(p$screen,e$ADAPTER_SUPPORT)
 phase<-'independent current joint audit';ja<-audit_joint(e,dat,a,j$config)
 phase<-'independent final audit';fa<-audit_final(e,dat,a,j$config)
 phase<-'metrics';metrics<-fit_metrics(dat,a$fit);derived<-NULL;derived_metrics<-NULL;derived_audit<-NULL
 if(isTRUE(j$config$derive_no_ic2)){
  phase<-'no IC2 companion';derived<-derive_no_ic2(e,dat,a);same_int(derived$breaks,a$fit$breaks)
  for(reg in derived$regimes)same_int(reg$selected,a$path$selected)
  derived_audit<-audit_no_ic2_companion(dat,a,derived)
  derived_metrics<-fit_metrics(dat,derived);assert_close(derived_metrics$full_MSE,derived_audit$independent_QR_full_path_MSE)
  stopifnot(identical(metrics$PCE,derived_metrics$PCE),identical(metrics$HD_infinite,derived_metrics$HD_infinite),identical(metrics$HD100,derived_metrics$HD100))
 }
 payload<-list(job=j,data=dat,input_digest=ih,source_hashes=build$source_hashes,review_code_hashes=freeze,result=a,fit_path_audit=fit_trace,audits=list(joint=ja,final=fa,NO_IC2=derived_audit),metrics=metrics,NO_IC2=derived,NO_IC2_metrics=derived_metrics)
 saveRDS(payload,paste0(full,'.tmp'));stopifnot(file.rename(paste0(full,'.tmp'),full))
 list(ok=TRUE,candidate_id=id,job=j,input_digest=ih,full_sha256=digest(file=full,algo='sha256'),metrics=metrics,NO_IC2_metrics=derived_metrics,NO_IC2_audit=derived_audit,joint_audit=ja,final_audit=fa,breaks=a$fit$breaks,d=a$screen$d,ah=a$hcv$ah,Ch=a$hcv$Ch,a1=a$a1cv$a1,source_hashes=build$source_hashes)
},error=function(err){
 failure<-file.path(out,paste0(id,'_failed.rds'));saveRDS(list(job=j,phase=phase,error=conditionMessage(err),data=dat,result=a,path_audit=if(is.null(e))NULL else e$path_audit),failure)
 list(ok=FALSE,candidate_id=id,job=j,phase=phase,error=conditionMessage(err),failure_artifact_sha256=digest(file=failure,algo='sha256'))
})
ans$elapsed_seconds<-as.numeric(difftime(Sys.time(),started,units='secs'));ans$host<-Sys.info()[['nodename']]
write_json(ans,paste0(dest,'.tmp'),auto_unbox=TRUE,pretty=TRUE,digits=17,na='null');stopifnot(file.rename(paste0(dest,'.tmp'),dest))
cat(id,if(ans$ok)'PASS'else'FAIL',ans$elapsed_seconds,'\n')
if(!ans$ok)quit(status=1)
