new_dgp1_setup <- function(directory) {
  source(file.path(directory,"development/Major02_near_T400_20260915/new_functions.R"),local=.GlobalEnv)
  source(file.path(directory,"development/Major02_DGP1_near_T_d24_20260915/new_data.R"),local=.GlobalEnv)
}
new_dgp1_fit <- function(dat) {
  f <- new_m024_scores(dat$X,dat$y)
  truth <- which(colSums(abs(dat$beta))>0);d<-dat$configuration$d
  stopifnot(length(truth)==12L,d==24L)
  f$selected<-lapply(1:7,function(k)head(order(f$scores[,k]),d));names(f$selected)<-colnames(f$scores)
  f$CR<-vapply(f$selected,function(s)mean(truth%in%s),numeric(1))
  f$boundary_gaps<-apply(f$scores,2,function(s){z<-sort(s);z[d+1]-z[d]})
  f$truth<-truth;f[c("scores","selected","CR","ranks","singular_values","condition","full_rank_sufficient","boundary_gaps","truth")]
}
new_dgp1_check <- function(dat,f,full=FALSE) {
  ref<-new_m024_reference(dat$X,dat$y)
  error<-max(abs(ref$scores-f$scores));stopifnot(error<1e-8,all(ref$rank==f$ranks))
  truth<-which(apply(dat$beta!=0,2,any));stopifnot(length(truth)==12L,identical(truth,f$truth))
  for(k in 1:7){sel<-order(ref$scores[,k],method="radix")[1:24];stopifnot(identical(sel,f$selected[[k]]),mean(truth%in%sel)==f$CR[k])}
  ix<-if(full)seq_len(ncol(dat$X))else order(ref$scores[,1])[24:25]
  actual<-vapply(ix,function(j)cancor(dat$X[,-j,drop=FALSE],dat$y)$cor[1]^2,numeric(1))
  ae<-max(abs(actual-f$scores[ix,1]));stopifnot(ae<1e-8)
  if(full)stopifnot(identical(head(order(actual),24),f$selected[[1]]))
  list(error=error,actual_error=ae,actual_complements=length(ix))
}
new_dgp1_preflight <- function(directory,entry) {
  new_dgp1_setup(directory)
  source(file.path(directory,"development/Major02_original_DGP_cost/new_sics_functions.R"))
  a<-new_m02_paper_dgp1(2004000001L);b<-new_dgp1_data(2004000001L,90L)
  for(k in c("X","y","beta","breaks","Q","kappa"))stopifnot(identical(a[[k]],b[[k]]))
  checks<-new_m024_read(file.path(directory,"results/Major02_DGP1_near_T_d24_20260915/preflight.rds"))$checks
  for(p in 160L){d<-new_dgp1_data(2009150101L,p);f<-new_dgp1_fit(d);checks[[as.character(p)]]<-new_dgp1_check(d,f);cat("PREFLIGHT",p,"PASS",f$CR,"\n");flush.console()}
  out<-file.path(directory,"results/Major02_DGP1_near_T_d24_20260915");dir.create(out,recursive=TRUE,showWarnings=FALSE)
  new_m024_write(file.path(out,"preflight_four.rds"),list(status="passed",checks=checks,generator_p90_exact_match=TRUE))
}
new_dgp1_run <- function(directory,entry) {
  new_dgp1_setup(directory)
  outbase<-file.path(directory,"results/Major02_DGP1_near_T_d24_20260915")
  stopifnot(new_m024_read(file.path(outbase,"preflight_four.rds"))$status=="passed")
  paths<-c(entry,file.path(directory,c("development/Major02_DGP1_near_T_d24_20260915/new_functions.R","development/Major02_DGP1_near_T_d24_20260915/new_data.R","development/Major02_near_T400_20260915/new_functions.R")),file.path(dirname(directory),"revision_docs/delegated/Major02/new_DGP1_near_T_d24_protocol_20260915.md"))
  sources<-setNames(vapply(paths,new_m024_hash,character(1)),paths)
  out<-file.path(outbase,paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()));stopifnot(!dir.exists(out));dir.create(out)
  spec<-list(T=400L,p=c(160L,380L,390L,398L),d=24L,seeds=2009150200L+1:200,rF=30L,true_support=12L,lambda=c(.0001,.001,.01,.1,1),sources=sources)
  new_m024_write(file.path(out,"specification.rds"),spec)
  for(i in 1:200)for(p in spec$p) {
    dat<-new_dgp1_data(spec$seeds[i],p)
    dp<-file.path(out,sprintf("data_p%d_%03d.rds",p,i));new_m024_write(dp,dat)
    ans<-tryCatch(list(status="complete",fit=new_dgp1_fit(dat)),error=function(e)list(status="failed",error=conditionMessage(e)))
    new_m024_write(file.path(out,sprintf("record_p%d_%03d.rds",p,i)),c(list(p=p,seed=dat$seed,data_sha256=new_m024_hash(dp)),ans))
    cat("COMMITTED",p,i,"/200",ans$status,"\n");flush.console()
  }
  stopifnot(identical(sources,setNames(vapply(paths,new_m024_hash,character(1)),paths)))
  new_m024_write(file.path(out,"completion.rds"),list(status="production_complete_pending_audit",records=800L));cat("RESULT",out,"\n")
}
new_dgp1_audit <- function(directory,entry) {
  new_dgp1_setup(directory)
  base<-file.path(directory,"results/Major02_DGP1_near_T_d24_20260915")
  roots<-list.dirs(base,recursive=FALSE);roots<-roots[file.exists(file.path(roots,"completion.rds"))];stopifnot(length(roots)==1)
  root<-roots[1];spec<-new_m024_read(file.path(root,"specification.rds"))
  for(p in names(spec$sources))stopifnot(new_m024_hash(p)==spec$sources[[p]])
  tables<-list();maxerr<-maxactual<-0;actualcount<-0L;hashes<-list()
  for(p in spec$p){cr<-changed<-matrix(NA_real_,200,7);minrank<-p;maxcond<-0
    for(i in 1:200){dp<-file.path(root,sprintf("data_p%d_%03d.rds",p,i));rp<-file.path(root,sprintf("record_p%d_%03d.rds",p,i));dat<-new_m024_read(dp);r<-new_m024_read(rp)
      stopifnot(r$status=="complete",r$seed==spec$seeds[i],dat$seed==r$seed,new_m024_hash(dp)==r$data_sha256)
      regen<-new_dgp1_data(spec$seeds[i],p);stopifnot(identical(dat,regen))
      z<-new_dgp1_check(dat,r$fit,full=i%in%c(1L,200L));maxerr<-max(maxerr,z$error);maxactual<-max(maxactual,z$actual_error);actualcount<-actualcount+z$actual_complements
      cr[i,]<-r$fit$CR;changed[i,]<-vapply(r$fit$selected,function(s)!setequal(s,r$fit$selected[[1]]),logical(1));minrank<-min(minrank,r$fit$ranks);maxcond<-max(maxcond,r$fit$condition)
      hashes[[dp]]<-new_m024_hash(dp);hashes[[rp]]<-new_m024_hash(rp)
      cat("AUDITED",p,i,"/200\n");flush.console()
    }
    colnames(cr)<-colnames(r$fit$scores);delta<-cr-cr[,1]
    tables[[as.character(p)]]<-data.frame(p=p,method=colnames(cr),n=200L,CR=colMeans(cr),MCSE=apply(cr,2,sd)/sqrt(200),difference=colMeans(delta),paired_MCSE=apply(delta,2,sd)/sqrt(200),full_support=colMeans(cr==1),changed_sets=colSums(changed),improved=colSums(delta>0),worsened=colSums(delta<0),min_complement_rank=minrank,max_condition=maxcond)
  }
  report<-list(status="all800_DGP1_scores_selections_CR_independently_verified",root=root,table=do.call(rbind,tables),max_score_error=maxerr,max_actual_cancor_error=maxactual,actual_complements=actualcount,raw_sha256=hashes)
  dest<-file.path(base,paste0("audit_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid(),".rds"));new_m024_write(dest,report)
  jsonlite::write_json(report[1:6],sub("rds$","json",dest),pretty=TRUE,auto_unbox=TRUE,digits=16)
  print(report$table);cat("AUDIT",dest,"\n")
}
