args<-commandArgs(TRUE);root<-normalizePath(args[1]);method<-args[2];design<-args[3];rep<-as.integer(args[4]);setwd(root)
base<-root;library(digest);library(jsonlite)
key<-sprintf('%s_%s_%03d',design,method,rep);dest<-file.path('results',key);stopifnot(!file.exists(paste0(dest,'.rds')),!file.exists(paste0(dest,'.json')))
freeze<-fromJSON('SOURCE_FREEZE.json',simplifyVector=FALSE);for(n in names(freeze$files))stopifnot(digest(file=n,algo='sha256')==freeze$files[[n]])
manifest<-fromJSON('INPUT_MANIFEST.json',simplifyVector=FALSE);entry<-Filter(function(x)x$design==design&&x$rep==rep,manifest$inputs)[[1]]
stopifnot(digest(file=entry$path,algo='sha256')==entry$sha)
w<-readRDS(entry$path);stopifnot(digest(w$payload,algo='sha256')==w$sha256);d<-w$payload
source('comparison.R');start<-proc.time();phase<-'estimation';est<-NULL;fit<-NULL
ans<-tryCatch({
 if(method=='A_BP'||method=='A'){
  source('joint_core.R');score_cache<-new.env(parent=emptyenv());est<-fit_A(d);fit<-r06_path(est$fit,length(d$y),ncol(d$X));fit$screen<-est$path$selected
  fits<-list(A=fit);detail<-list(A=est)
  if(method=='A_BP'){fits$SICS_BP<-bp_fit(d,est$path$selected);detail$SICS_BP<-fits$SICS_BP; detail$SICS_BP_sensitivity<-lapply(c(.15,.2),function(h){q<-bp_fit(d,est$path$selected,h);list(h=h,fit=q,metrics=metrics_common(d,q))})}
 } else if(method=='TX'){
  wanted<-c('codex_assert','new_tx_ols','new_tx_segments','new_tx_ic','new_tx_gfrs','new_tx_design','new_tx_bea','new_tx_agl','new_tx_alasso','new_tx_lasso_polish','new_tx_alasso_cv')
  code<-parse('tx_source.R');for(x in code)if(is.call(x)&&as.character(x[[1]])%in%c('<-','=')&&as.character(x[[2]])%in%wanted)eval(x)
  stopifnot(all(vapply(wanted,exists,logical(1))))
  txt<-paste(deparse(new_tx_agl,width.cutoff=500L),collapse='\n');stopifnot(grepl('maxit = 1000000L',txt,fixed=TRUE));new_tx_agl<-eval(parse(text=gsub('maxit = 1000000L','maxit = 10000000L',txt,fixed=TRUE)))
  fit<-tx_cv(d);fits<-list(TX=fit);detail<-list(TX=fit)
 } else if(method=='SLasso'){fit<-slasso(d);fits<-list(SLasso=fit);detail<-fits
 } else if(method=='DP'){
  compiled<-fromJSON('COMPILED_SHA256.json',simplifyVector=FALSE);for(n in names(compiled))stopifnot(digest(file=n,algo='sha256')==compiled[[n]]);source('lb_dp.R');lb_compile(root,cache_directory=file.path(root,'build_clean'));fit<-lb_fit(as.numeric(d$y),as.matrix(d$X));fits<-list(DP=fit);detail<-fits
 } else if(method=='Fusion'){
  folder<-file.path('fusion_details',sprintf('%s_%03d',design,rep));dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  input<-file.path(folder,'observed.bin');con<-file(input,'wb');writeBin(as.double(cbind(d$y,1,d$X)),con,size=8,endian='little');close(con)
  py<-Sys.getenv('C10_PYTHON','/root/miniconda3/bin/python');status<-system2(py,c('fit_worker.py',input,length(d$y),ncol(d$X)+1L,folder),stdout=file.path(folder,'solver.log'),stderr=file.path(folder,'solver.err'))
  result<-fromJSON(file.path(folder,'result.json'),simplifyVector=FALSE);stopifnot(status==0,result$status=='ok',result$input_sha256==digest(file=input,algo='sha256'))
  stopifnot(file.info(file.path(folder,'path.bin'))$size==8*length(d$y)*(ncol(d$X)+1L));con<-file(file.path(folder,'path.bin'),'rb');B<-matrix(readBin(con,'double',n=length(d$y)*(ncol(d$X)+1L),size=8,endian='little'),length(d$y));close(con)
  br<-scan(file.path(folder,'breaks.txt'),quiet=TRUE,what=integer());fit<-list(path=B[,-1,drop=FALSE],intercepts=B[,1],breaks=br,screen=NULL)
  fits<-list(Fusion=fit);detail<-list(Fusion=result)
 } else stop('unknown method')
 phase<-'independent metrics';met<-lapply(fits,function(f){m<-metrics_common(d,f);stopifnot(abs(m[['full_MSE']]-sum((f$path-d$truth)^2)/nrow(d$truth))<1e-10);m})
 list(ok=TRUE,metrics=met,fits=fits,detail=detail)
},error=function(e)list(ok=FALSE,error=conditionMessage(e),phase=phase,partial_est=est))
record<-list(method=method,design=design,rep=rep,seed=d$seed,input_sha256=entry$sha,source_freeze_sha256=digest(file='SOURCE_FREEZE.json',algo='sha256'),answer=ans,elapsed=(proc.time()-start)[3],utc=format(Sys.time(),tz='UTC'),session=capture.output(sessionInfo()))
tmp<-paste0(dest,'.rds.tmp');saveRDS(record,tmp);stopifnot(file.rename(tmp,paste0(dest,'.rds')))
receipt<-list(ok=ans$ok,method=method,design=design,rep=rep,input_sha256=entry$sha,source_freeze_sha256=record$source_freeze_sha256,output_sha256=digest(file=paste0(dest,'.rds'),algo='sha256'),elapsed=record$elapsed,metrics=ans$metrics,error=ans$error,utc=record$utc)
write_json(receipt,paste0(dest,'.json.tmp'),auto_unbox=TRUE,pretty=TRUE,digits=17,na='null');stopifnot(file.rename(paste0(dest,'.json.tmp'),paste0(dest,'.json')))
quit(status=if(ans$ok)0L else 1L)
