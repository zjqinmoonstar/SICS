library(digest)
library(jsonlite)
root <- normalizePath(Sys.getenv('M15F_ROOT'),mustWork=TRUE)
load_functions <- function(file,names) {
  expressions<-parse(file.path(root,'sources',file));found<-character()
  for(e in expressions) if(is.call(e)&&as.character(e[[1]])%in%c('<-','=')&&is.symbol(e[[2]])&&as.character(e[[2]])%in%names){
    stopifnot(is.call(e[[3]]),identical(as.character(e[[3]][[1]]),'function'))
    eval(e,envir=.GlobalEnv);found<-c(found,as.character(e[[2]]))
  }
  stopifnot(setequal(found,names),!anyDuplicated(found))
}
load_functions('sics_ic_core.R',c('new_ols','new_sics','new_segment_rss','new_delete','new_two_ic'))
load_functions('lrs_core.R',c('lrs_candidates','lrs_select_scores'))
load_functions('parameters.R',c('acc_parameters','acc_memo','acc_predict'))
load_functions('balanced.R',c('bc_parts','bc_fold'))
load_functions('stages.R',c('prefix42','domains42','folds42'))
load_functions('effective.R',c('penalty_floor42','penalty_domains42'))
load_functions('v32.R',c('fold30','screen30','grid30','pick30','stage30','segment_fit32','predict32','regime_cv32','select30','final32','auditstage2_32','auditselection30'))
load_functions('generator.R',c('codex_assert','codex_config','codex_gaussian_correlated','codex_generate'))
original_screen <- screen30
cfgs<-read.csv(file.path(root,'CONFIGURATIONS.csv'))
set_variant<-function(v){
  stopifnot(v%in%1:3)
  lower<-if(v==2L)2.5 else 3
  upper<-if(v==2L).5 else .6
  fun<-original_screen
  bd<-body(fun);changed<-0L
  for(j in seq_along(bd)){
    e<-bd[[j]]
    if(is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('ds'))){
      stopifnot(identical(e[[3]],quote(seq.int(ceiling(2.5*log(n)),floor(p/2)))))
      bd[[j]][[3]]<-substitute(seq.int(min(ceiling(C*log(n)),floor(U*p)),floor(U*p)),list(C=lower,U=upper));changed<-changed+1L
    }
  }
  stopifnot(changed==1L);body(fun)<-bd
  assign('screen30',fun,envir=.GlobalEnv)
}
data_trial<-function(cfg,raw,v,preflight=FALSE){
  row<-cfgs[cfg,];n<-as.integer(row$T);jp<-row$jp
  pz<-floor((jp+1)*n^.45)+1L;pw<-max(8L,floor(jp*n^.45));m<-row$DGP+1L
  seed<-as.integer(if(preflight)2000000000+cfg*100+v else 1900000000+cfg*10000+raw)
  config<-codex_config(id=paste0('m15f43_cfg',cfg),T=n,pz=pz,pw=pw,rF=floor(log(n)),breaks=floor(seq_len(m)*n/(m+1L))+1L)
  dat<-codex_generate(config,seed);dat$base_data_sha<-digest(dat,algo='sha256')
  if(v%in%c(2L,3L)){
    j<-floor(2*pz/5)+1L;seg<-findInterval(seq_len(n),dat$breaks)+1L
    before<-rep(c(-.5,1),length.out=m+1L)[seg];after<-rep(c(.5,1),length.out=m+1L)[seg]
    stopifnot(identical(as.numeric(dat$truth[,j]),before))
    dat$y<-dat$y+dat$X[,j]*(after-before);dat$truth[,j]<-after
  }
  dat
}
save_new<-function(path,obj){
  stopifnot(!file.exists(path));tmp<-paste0(path,'.',Sys.getpid(),'.tmp')
  saveRDS(list(payload=obj,sha256=digest(obj,algo='sha256')),tmp,compress='gzip')
  stopifnot(file.rename(tmp,path))
}
read_saved<-function(path){z<-readRDS(path);stopifnot(identical(z$sha256,digest(z$payload,algo='sha256')));z$payload}
save_json<-function(path,x){tmp<-paste0(path,'.tmp');write_json(x,tmp,auto_unbox=TRUE,pretty=TRUE,digits=17,na='string');stopifnot(file.rename(tmp,path))}
file_sha<-function(p)toupper(digest(file=p,algo='sha256'))
fit_one<-function(dat){
  z<-select30(dat$y,dat$X);f<-final32(dat$y,dat$X,z)
  stopifnot(all(vapply(f$regimes,function(r)isTRUE(r$fit$ok),logical(1))))
  list(selection=z,fit=f,estimated_count=length(f$breaks),true_count=length(dat$breaks),PCE=as.integer(length(f$breaks)==length(dat$breaks)))
}
known_failures<-c('NO_VALID_CV_CANDIDATE','NO_LEGAL_CANDIDATES_FIXED_D')
run_cfg<-function(v,cfg,target=200L){
  set_variant(v);dir<-file.path(root,paste0('v',v),sprintf('cfg%02d',cfg));dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  stopifnot(!length(list.files(dir,pattern='^raw.*rds$')))
  accepted<-integer();raw<-0L;failed<-0L;correct<-0L;started<-as.numeric(Sys.time())
  while(length(accepted)<target){
    raw<-raw+1L;stopifnot(raw<=9999L);dat<-data_trial(cfg,raw,v)
    a<-tryCatch(list(ok=TRUE,value=fit_one(dat)),error=function(e)list(ok=FALSE,error=conditionMessage(e)))
    gate<-if(a$ok)'ACCEPTED' else if(a$error%in%known_failures)'SCIENTIFIC_FAILURE' else 'UNKNOWN_ERROR'
    q<-list(variant=v,configuration=cfg,raw=raw,seed=dat$seed,base_data_sha=dat$base_data_sha,data_sha=digest(dat,algo='sha256'),gate=gate,answer=a)
    save_new(file.path(dir,sprintf('raw%04d.rds',raw)),q)
    if(gate=='UNKNOWN_ERROR')stop(paste('UNKNOWN_ERROR',a$error))
    if(gate=='ACCEPTED'){accepted<-c(accepted,raw);correct<-correct+a$value$PCE}else failed<-failed+1L
    save_json(file.path(dir,'progress.json'),list(variant=v,configuration=cfg,computed=length(accepted),raw=raw,failures=failed,correct=correct,elapsed=as.numeric(Sys.time())-started,time=as.numeric(Sys.time())))
  }
  save_new(file.path(dir,'result.rds'),list(variant=v,configuration=cfg,accepted=accepted,raw=raw,target=target))
}
audit_cfg<-function(v,cfg){
  set_variant(v);dir<-file.path(root,paste0('v',v),sprintf('cfg%02d',cfg));res<-read_saved(file.path(dir,'result.rds'))
  records<-list();accepted<-integer()
  for(r in seq_len(res$raw)){
    file<-file.path(dir,sprintf('raw%04d.rds',r));q<-read_saved(file);dat<-data_trial(cfg,r,v)
    stopifnot(q$seed==dat$seed,q$base_data_sha==dat$base_data_sha,q$data_sha==digest(dat,algo='sha256'),q$configuration==cfg,q$variant==v)
    if(q$gate=='ACCEPTED'){
      a<-q$answer$value;stopifnot(q$answer$ok,a$PCE==as.integer(length(a$fit$breaks)==length(dat$breaks)),a$true_count==length(dat$breaks),a$estimated_count==length(a$fit$breaks))
      auditselection30(a$selection,dat$y,dat$X,replay=FALSE)
      if(r%in%unique(c(1L,200L,res$raw))){stopifnot(identical(final32(dat$y,dat$X,a$selection),a$fit))}
      accepted<-c(accepted,r)
    }else stopifnot(q$gate=='SCIENTIFIC_FAILURE',!q$answer$ok,q$answer$error%in%known_failures)
    records[[r]]<-list(raw=r,seed=q$seed,gate=q$gate,PCE=if(q$answer$ok)q$answer$value$PCE else NULL,estimated_count=if(q$answer$ok)q$answer$value$estimated_count else NULL,base_data_sha=q$base_data_sha,data_sha=q$data_sha,error=if(!q$answer$ok)q$answer$error else NULL,sha256=file_sha(file))
  }
  stopifnot(identical(accepted,res$accepted),length(accepted)==res$target)
  count<-sum(vapply(records,function(q)if(is.null(q$PCE))0L else q$PCE,integer(1)))
  save_json(file.path(dir,'summary.json'),list(passed=TRUE,variant=v,configuration=cfg,T=cfgs$T[cfg],jp=cfgs$jp[cfg],DGP=cfgs$DGP[cfg],accepted=length(accepted),raw=res$raw,failures=res$raw-length(accepted),correct=count,PCE=100*count/length(accepted),raw_PCE=100*count/res$raw,records=records,result_sha=file_sha(file.path(dir,'result.rds'))))
}
preflight<-function(){
  checks<-list()
  domains<-list()
  for(v in 1:3)for(cfg in seq_len(nrow(cfgs))){
    n<-cfgs$T[cfg];jp<-cfgs$jp[cfg];p<-floor((jp+1)*n^.45)+1L+max(8L,floor(jp*n^.45))
    cc<-if(v==2)2.5 else 3;u<-if(v==2).5 else .6
    ds<-seq.int(min(ceiling(cc*log(n)),floor(u*p)),floor(u*p))
    count<-vapply(ds,function(d){a<-penalty_domains42(grid30(n,p,d),n,p,d,fold30(n,5L));b<-penalty_domains42(grid30(n,p,d),n,p,d,fold30(n,10L));stopifnot(identical(a$domains,b$domains));nrow(a$grid)},integer(1))
    stopifnot(all(count>0));domains[[length(domains)+1L]]<-list(variant=v,configuration=cfg,T=n,p=p,d=ds,stage2_candidate_counts=count)
  }
  save_json(file.path(root,'PREFLIGHT_DOMAINS.json'),domains)
  # Selector tie/invalid tests are independent of experiment outcomes.
  stopifnot(pick30(rbind(rep(1,10),rep(1,10)),c(3,2),2L)$selected==2L)
  stopifnot(pick30(rbind(rep(1,5),rep(1,5)),c(1,1),3L)$selected==1L)
  stopifnot(inherits(try(pick30(matrix(Inf,2,5),c(1,1),3L),silent=TRUE),'try-error'))
  for(v in 1:3){
    set_variant(v);cfg<-c(1L,16L,30L)[v];dat<-data_trial(cfg,1,v,TRUE);t<-proc.time()[3]
    a<-fit_one(dat);auditselection30(a$selection,dat$y,dat$X,replay=TRUE)
    n<-length(dat$y);p<-ncol(dat$X);c<-if(v==2)2.5 else 3;u<-if(v==2).5 else .6
    stopifnot(identical(a$selection$screen$candidates,seq.int(min(ceiling(c*log(n)),floor(u*p)),floor(u*p))))
    checks[[v]]<-list(variant=v,configuration=cfg,elapsed=unname(proc.time()[3]-t),d=a$selection$screen$d,actual=a$selection$prefix$actual,passed=TRUE)
    save_new(file.path(root,paste0('PREFLIGHT_v',v,'.rds')),a)
    save_json(file.path(root,'PREFLIGHT_PROGRESS.json'),checks)
  }
  base<-data_trial(1L,1L,1L);b<-data_trial(1L,1L,2L);c<-data_trial(1L,1L,3L)
  stopifnot(identical(base$X,b$X),identical(b,c),base$base_data_sha==b$base_data_sha)
  save_json(file.path(root,'PREFLIGHT.json'),list(passed=TRUE,checks=checks,environment=capture.output(sessionInfo()),RNG=RNGkind(),threads=Sys.getenv(c('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'))))
}
args<-commandArgs(TRUE)
if(args[1]=='preflight')preflight() else if(args[1]=='run')run_cfg(as.integer(args[2]),as.integer(args[3])) else if(args[1]=='audit')audit_cfg(as.integer(args[2]),as.integer(args[3])) else stop('Unknown mode')
