argv<-commandArgs(TRUE)
stopifnot(length(argv)%in%3:4L)
dest<-argv[1L];rep_id<-as.integer(argv[2L]);stopifnot(rep_id%in%1:200)
here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1L]),winslash='/'))
base<-here;source(file.path(base,'joint_core.R'));source(file.path(base,'refinement.R'))
source(file.path(here,'historical_t600','m14_design.R'))
T <- 500L
seed <- as.integer(argv[3]);stopifnot(is.finite(seed))
dates<-if(length(argv)>3L)argv[4L] else "grid"
stopifnot(!file.exists(dest))
dat <- m14_generate(T,1.25,seed,dates)
breaks <- dat$breaks
stopifnot(identical(breaks,if(dates=="paper")c(161L,351L) else c(159L,346L)))
score <- function(f) {
  B <- matrix(0,T,ncol(dat$X)); b_hat<-f$breaks; pts<-c(1L,b_hat,T+1L)
  for(j in seq_along(f$regimes)){
    g<-f$regimes[[j]]; ix<-pts[j]:(pts[j+1L]-1L)
    if(length(g$selected)) B[ix,g$selected]<-matrix(g$fit$beta,length(ix),length(g$selected),byrow=TRUE)
  }
  HD <- if(!length(b_hat)) Inf else { d<-abs(outer(b_hat,breaks,"-"));max(apply(d,1L,min),apply(d,2L,min)) }
  list(PCE=length(b_hat)==length(breaks),HD100=if(is.finite(HD))100*HD/T else NULL,
       HD_infinite=!is.finite(HD),path_mse=mean(rowSums((B-dat$truth)^2)),est_breaks=b_hat)
}
a<-fit_A(dat); pre<-list(breaks=a$fit$breaks,screen=a$path$selected,actual=list(h=a$path$h))
pre$objective_screen<-sort(unique(as.integer(unlist(lapply(a$fit$regimes,function(g)g$selected)))))
ref<-m14_refine(dat$y,dat$X,pre);pre$breaks<-ref$breaks
cv<-reference_cv(dat$y,dat$X,pre); f<-final32(dat$y,dat$X,list(prefix=pre,stage3=cv))
stopifnot(length(f$breaks)==length(a$fit$breaks))
res<-list(ok=TRUE,replication=rep_id,seed=seed,T=T,true_breaks=breaks,A=score(a$fit),BSR3=score(f),refinement_status=ref$status)
jsonlite::write_json(res,paste0(dest,".tmp"),auto_unbox=TRUE,digits=17,pretty=TRUE)
stopifnot(file.rename(paste0(dest,".tmp"),dest))
