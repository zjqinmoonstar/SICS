new_m024_hash <- function(p)digest::digest(file=p,algo="sha256")
new_m024_write <- function(p,x){stopifnot(!file.exists(p));saveRDS(list(payload=x,sha256=digest::digest(x,algo="sha256")),p);invisible(new_m024_read(p))}
new_m024_read <- function(p){e<-readRDS(p);stopifnot(identical(e$sha256,digest::digest(e$payload,algo="sha256")));e$payload}
new_m024_data <- function(seed){RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(seed);X<-matrix(rnorm(400*398),400,398);list(X=X,y=rowSums(X[,1:5])+rnorm(400,sd=2),seed=seed)}
new_m024_scores <- function(X,y) {
  Z<-scale(X);v<-as.numeric(scale(y));n<-nrow(Z);p<-ncol(Z);a<-svd(Z)
  u<-as.numeric(crossprod(a$u,v));ev<-a$d^2/(n-1);q<-a$d*u/(n-1)
  b<-as.numeric(a$v%*%(u/a$d));diagH<-as.numeric(a$v^2%*%(1/ev))
  original<-sum(u^2)/(n-1)-b^2/diagH
  ginv<-original;ranks<-rep(p-1L,p);sufficient<-min(ev)>max(ev)*sqrt(.Machine$double.eps)
  if(!sufficient) {
    S<-crossprod(Z)/(n-1);cc<-as.numeric(crossprod(Z,v)/(n-1))
    for(i in 1:p){ix<-setdiff(1:p,i);e<-eigen(S[ix,ix],symmetric=TRUE);keep<-e$values>max(e$values)*sqrt(.Machine$double.eps);qq<-as.numeric(crossprod(e$vectors,cc[ix]));ginv[i]<-sum(qq[keep]^2/e$values[keep]);ranks[i]<-sum(keep)}
  }
  lambda<-c(1e-4,1e-3,.01,.1,1)
  ridge<-vapply(lambda,function(l){w<-1/(ev+l);bb<-as.numeric(a$v%*%(q*w));hh<-as.numeric(a$v^2%*%w);(sum(q^2*w)-bb^2/hh)/(1+l)},numeric(p))
  scores<-cbind(cancor=original,ginv=ginv,ridge);colnames(scores)<-c("cancor","ginv",paste0("ridge_",lambda))
  stopifnot(all(is.finite(scores)))
  selected<-lapply(1:7,function(k)head(order(scores[,k]),12));names(selected)<-colnames(scores)
  CR<-vapply(selected,function(s)sum(s%in%1:5)/5,numeric(1))
  list(scores=scores,selected=selected,CR=CR,ranks=ranks,
    singular_values=a$d,condition=max(a$d)/min(a$d),full_rank_sufficient=sufficient,
    boundary_gaps=apply(scores,2,function(s){z<-sort(s);z[13]-z[12]}))
}
new_m024_reference <- function(X,y) {
  n<-nrow(X);p<-ncol(X);Z<-sweep(X,2,colMeans(X));Z<-sweep(Z,2,sqrt(colSums(Z^2)/(n-1)),"/")
  v<-y-mean(y);v<-v/sqrt(sum(v^2)/(n-1));qrZ<-qr(Z,tol=1e-7,LAPACK=FALSE);stopifnot(qrZ$rank==p)
  beta<-as.numeric(qr.coef(qrZ,v));Ri<-backsolve(qr.R(qrZ),diag(p));hh<-numeric(p);hh[qrZ$pivot]<-rowSums(Ri^2)*(n-1)
  original<-1-sum(qr.resid(qrZ,v)^2)/(n-1)-beta^2/hh
  S<-crossprod(Z)/(n-1);cc<-as.numeric(crossprod(Z,v)/(n-1));eig<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
  ginv<-original;rank<-rep(p-1,p)
  if(min(eig)<=max(eig)*sqrt(.Machine$double.eps)) {
    for(i in 1:p){d<-svd(Z[,-i,drop=FALSE],nv=0);keep<-d$d^2>max(d$d^2)*sqrt(.Machine$double.eps);ginv[i]<-sum(crossprod(d$u[,keep,drop=FALSE],v)^2)/(n-1);rank[i]<-sum(keep)}
  }
  ridge<-vapply(c(1e-4,1e-3,.01,.1,1),function(l){H<-chol2inv(chol(S+diag(l,p)));b<-as.numeric(H%*%cc);(sum(cc*b)-b^2/diag(H))/(1+l)},numeric(p))
  list(scores=cbind(original,ginv,ridge),rank=rank)
}
new_m024_actual_cancor <- function(X,y,scores,full=FALSE) {
  ix<-if(full)seq_len(ncol(X))else order(scores[,1])[12:13]
  values<-vapply(ix,function(i)cancor(X[,-i,drop=FALSE],y)$cor[1]^2,numeric(1))
  err<-max(abs(values-scores[ix,1]));stopifnot(err<1e-8)
  if(full)stopifnot(identical(head(order(values),12),head(order(scores[,1]),12)))
  list(complements=ix,error=err,full=full)
}
new_m024_run <- function(directory,entry) {
  paths<-c(entry,file.path(directory,"development/Major02_near_T400_20260915/new_functions.R"),
    file.path(directory,"new_R1_Major02_near_T400_audit_20260915.R"),
    file.path(dirname(directory),"revision_docs/delegated/Major02/new_near_T400_protocol_20260915.md"),
    file.path(dirname(directory),"audit_tools/new_run_Major02_near_T400_controlled_20260915.py"))
  sources<-setNames(vapply(paths,new_m024_hash,character(1)),paths)
  out<-file.path(directory,"results/Major02_near_T400_20260915",paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
  spec<-list(T=400L,p=c(160L,360L,398L),d=12L,truth=1:5,seeds=2009150200L+1:200,
    lambda=c(1e-4,1e-3,.01,.1,1),sources=sources,R=R.version.string,scope="Equivalent original SICS score via SVD deletion; actual cancor checks in independent audit")
  new_m024_write(file.path(out,"specification.rds"),spec)
  for(j in 1:200){dat<-new_m024_data(spec$seeds[j]);new_m024_write(file.path(out,sprintf("data_%03d.rds",j)),dat)
    for(p in spec$p){warnings<-character();ans<-tryCatch(withCallingHandlers(list(status="complete",fit=new_m024_scores(dat$X[,1:p],dat$y)),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)list(status="failed",error=conditionMessage(e)))
      new_m024_write(file.path(out,sprintf("record_p%d_%03d.rds",p,j)),c(list(seed=dat$seed,p=p,data_sha256=digest::digest(dat,algo="sha256"),warnings=warnings),ans))}
    if(j%%10==0){cat("COMMITTED_T400",j,"/200\n");flush.console()}}
  stopifnot(identical(sources,setNames(vapply(paths,new_m024_hash,character(1)),paths)))
  new_m024_write(file.path(out,"completion.rds"),list(status="production_complete_pending_independent_audit",records=600L,sources=sources));cat("RESULT_DIRECTORY",out,"\n")
}
new_m024_audit <- function(directory,entry) {
  roots<-list.dirs(file.path(directory,"results/Major02_near_T400_20260915"),recursive=FALSE);roots<-roots[file.exists(file.path(roots,"completion.rds"))];stopifnot(length(roots)==1)
  root<-roots[1];spec<-new_m024_read(file.path(root,"specification.rds"));for(path in names(spec$sources))stopifnot(new_m024_hash(path)==spec$sources[[path]])
  all<-list();maxerr<-0;maxactual<-0;actual_count<-0L;files<-c(file.path(root,"specification.rds"),file.path(root,"completion.rds"))
  for(p in spec$p){metrics<-changes<-matrix(NA_real_,200,7);conditions<-numeric(200);minimum_rank<-Inf;gaps<-matrix(NA_real_,200,7)
    for(j in 1:200){dp<-file.path(root,sprintf("data_%03d.rds",j));rp<-file.path(root,sprintf("record_p%d_%03d.rds",p,j));dat<-new_m024_read(dp);rec<-new_m024_read(rp);files<-c(files,dp,rp)
      stopifnot(rec$p==p,dat$seed==spec$seeds[j],rec$seed==dat$seed,rec$data_sha256==digest::digest(dat,algo="sha256"))
      RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(spec$seeds[j]);XX<-matrix(rnorm(159200),400,398);yy<-apply(XX[,1:5],1,sum)+rnorm(400,0,2)
      stopifnot(identical(XX,dat$X),max(abs(yy-dat$y))<1e-14)
      if(rec$status!="complete")stop("Retained production failure needs explicit review: ",rp)
      ref<-new_m024_reference(dat$X[,1:p],dat$y);err<-max(abs(ref$scores-rec$fit$scores));stopifnot(err<1e-8);maxerr<-max(maxerr,err)
      check<-new_m024_actual_cancor(dat$X[,1:p],dat$y,ref$scores,full=j%in%c(1,200));maxactual<-max(maxactual,check$error);actual_count<-actual_count+length(check$complements)
      for(k in 1:7){selected<-sort.list(ref$scores[,k],method="radix")[1:12];stopifnot(identical(selected,rec$fit$selected[[k]]));metrics[j,k]<-sum(match(1:5,selected,nomatch=0)>0)/5;changes[j,k]<-!setequal(selected,rec$fit$selected[[1]])}
      stopifnot(max(abs(metrics[j,]-rec$fit$CR))==0,all(ref$rank==rec$fit$ranks));minimum_rank<-min(minimum_rank,ref$rank);conditions[j]<-rec$fit$condition;gaps[j,]<-rec$fit$boundary_gaps
      if(j%%20==0){cat("AUDIT_T400",p,j,"/200\n");flush.console()}}
    colnames(metrics)<-colnames(rec$fit$scores);delta<-metrics-metrics[,1]
    tab<-data.frame(p=p,method=colnames(metrics),n=200L,failures=0L,CR=colMeans(metrics),MCSE=apply(metrics,2,sd)/sqrt(200),difference=colMeans(delta),paired_MCSE=apply(delta,2,sd)/sqrt(200),full_support=colMeans(metrics==1),changed=colSums(changes),improved=colSums(delta>0),worsened=colSums(delta<0),same=colSums(delta==0))
    all[[as.character(p)]]<-list(table=tab,CR=metrics,min_rank=minimum_rank,max_condition=max(conditions),min_boundary_gap=apply(gaps,2,min));print(tab)}
  files<-unique(files);report<-list(status="independently_audited_all_600",root=root,maximum_score_error=maxerr,maximum_actual_cancor_error=maxactual,actual_cancor_complements=actual_count,results=all,source_sha256=spec$sources,audit_entry_sha256=new_m024_hash(entry),raw_sha256=setNames(vapply(files,new_m024_hash,character(1)),files))
  out<-file.path(directory,"results/Major02_near_T400_20260915",paste0("audit_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid(),".rds"));new_m024_write(out,report);cat("AUDIT_REPORT",out,"\n")
}
