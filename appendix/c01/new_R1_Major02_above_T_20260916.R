invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
Sys.setenv(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
entry<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)),winslash="/")
directory<-dirname(entry)
source(file.path(directory,"development/Major02_near_T400_20260915/new_functions.R"))
source(file.path(directory,"development/Major02_above_T_20260916/new_data.R"))
base<-file.path(directory,"results/Major02_above_T_20260916");dir.create(base,showWarnings=FALSE)
out<-file.path(base,paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()));stopifnot(!dir.exists(out));dir.create(out)
spec<-list(T=400L,p=c(402L,410L),d=24L,true_support=12L,replications=20L,seeds=2009150200L+1:20,lambda=c(.0001,.001,.01,.1,1),tolerance=sqrt(.Machine$double.eps),scope="20 paired exploratory replications per dimension; reused seed list, new realized data; no manuscript edits",sources=setNames(vapply(c(entry,file.path(directory,"development/Major02_above_T_20260916/new_data.R")),new_m024_hash,character(1)),c(entry,file.path(directory,"development/Major02_above_T_20260916/new_data.R"))))
new_m024_write(file.path(out,"specification.rds"),spec)
cat("RESULT_ROOT",out,"\n");flush.console()
fit<-function(dat,fullcheck=FALSE){
 Z<-scale(dat$X);v<-as.numeric(scale(dat$y));n<-nrow(Z);p<-ncol(Z)
 K<-tcrossprod(Z)/(n-1);scores<-matrix(NA_real_,p,6);ranks<-integer(p)
 colnames(scores)<-c("ginv",paste0("ridge_",spec$lambda))
 for(j in seq_len(p)){
   e<-eigen(K-tcrossprod(Z[,j])/(n-1),symmetric=TRUE)
   keep<-e$values>max(e$values)*spec$tolerance
   proj<-as.numeric(crossprod(e$vectors,v))^2/(n-1)
   scores[j,1]<-sum(proj[keep]);ranks[j]<-sum(keep)
   ev<-pmax(0,e$values)
   for(k in seq_along(spec$lambda)){l<-spec$lambda[k];scores[j,k+1]<-sum(proj*ev/(ev+l))/(1+l)}
 }
 selected<-lapply(seq_len(ncol(scores)),function(k)head(order(scores[,k],method="radix"),24));names(selected)<-colnames(scores)
 truth<-which(colSums(dat$beta!=0)>0);stopifnot(length(truth)==12)
 # Independent complement SVD at each method's selection boundary and deterministic dispersed indices.
 ix<-if(fullcheck)seq_len(p)else sort(unique(c(1L,round(p/2),p,unlist(lapply(1:6,function(k)order(scores[,k])[24:25])))))
 errors<-numeric();actual<-numeric()
 for(j in ix){
   b<-svd(Z[,-j,drop=FALSE],nv=0);ev<-b$d^2/(n-1);proj<-as.numeric(crossprod(b$u,v))^2/(n-1)
   keep<-ev>max(ev)*spec$tolerance
   ref<-c(sum(proj[keep]),vapply(spec$lambda,function(l)sum(proj*ev/(ev+l))/(1+l),numeric(1)))
   errors<-c(errors,max(abs(ref-scores[j,])));stopifnot(sum(keep)==ranks[j])
   actual<-c(actual,cancor(Z[,-j,drop=FALSE],v)$cor[1]^2)
 }
 stopifnot(all(is.finite(scores)),max(errors)<1e-8)
 list(scores=scores,selected=selected,truth=truth,CR=vapply(selected,function(s)mean(truth%in%s),numeric(1)),rank=ranks,spread=apply(scores,2,function(s)diff(range(s))),boundary_gap=apply(scores,2,function(s)diff(sort(s)[24:25])),independent_check=list(indices=ix,max_error=max(errors),actual_cancor_range=range(actual)))
}
rows<-list();checks<-list()
for(p in spec$p){
 cr<-matrix(NA_real_,20,6);rankrange<-c(Inf,-Inf);spread<-matrix(NA_real_,20,6);gaps<-spread
 for(i in 1:20){
  dat<-new_above_data(spec$seeds[i],p);dp<-file.path(out,sprintf("data_p%d_%03d.rds",p,i));new_m024_write(dp,dat)
  f<-fit(dat,fullcheck=i==1L)
  new_m024_write(file.path(out,sprintf("record_p%d_%03d.rds",p,i)),list(status="complete",p=p,seed=dat$seed,data_sha256=new_m024_hash(dp),fit=f))
  cr[i,]<-f$CR;spread[i,]<-f$spread;gaps[i,]<-f$boundary_gap;rankrange<-range(c(rankrange[is.finite(rankrange)],f$rank))
  checks[[paste(p,i)]]<-f$independent_check
  cat("COMMITTED_CHECKED",p,i,"/20",paste(round(100*f$CR,2),collapse=" "),"\n");flush.console()
 }
 colnames(cr)<-colnames(f$scores);delta<-cr-cr[,1]
 rows[[as.character(p)]]<-data.frame(p=p,method=colnames(cr),n=20L,CR=colMeans(cr),MCSE=apply(cr,2,sd)/sqrt(20),full_support=colMeans(cr==1),difference_from_ginv=colMeans(delta),paired_MCSE=apply(delta,2,sd)/sqrt(20),min_rank=rankrange[1],max_rank=rankrange[2],min_score_spread=apply(spread,2,min),min_boundary_gap=apply(gaps,2,min))
}
stopifnot(all(vapply(names(spec$sources),new_m024_hash,character(1))==spec$sources))
report<-list(status="40_exploratory_cases_complete_with_independent_boundary_checks",root=out,table=do.call(rbind,rows),checks=checks,specification=spec)
new_m024_write(file.path(out,"completion.rds"),report)
jsonlite::write_json(report,file.path(out,"summary.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
print(report$table);cat("COMPLETE",out,"\n")
