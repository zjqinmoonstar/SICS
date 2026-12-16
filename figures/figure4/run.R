args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:3)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
base <- dirname(normalizePath(script))
dir.create(args[1],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[1])
source(file.path(base,"joint_core.R"))
g <- new.env(); sys.source(file.path(base,"generator.R"),g)
RNGkind("Mersenne-Twister","Inversion","Rejection")
gen<-function(job, bp){
 T<-job$T; pz<-as.integer(floor((job$jp+1)*T^.45)+1L);rf<-as.integer(floor((job$jp+3)*log(T))+1L);K<-job$dgp+2L
 v<-g$codex_generate(g$codex_config(T=T,pz=pz,pw=pz,rF=rf,breaks=as.integer(bp)),job$seed)
 target<-floor(2*pz/5)+1L;seg<-findInterval(1:T,v$breaks)+1L;before<-rep(c(-.5,1),length.out=K)[seg];after<-rep(c(.5,1),length.out=K)[seg]
 stopifnot(identical(as.numeric(v$truth[,target]),before))
 v$y<-v$y+v$X[,target]*(after-before);v$truth[,target]<-after
 v
}

lo <- if(length(args)>=2L) as.integer(args[2]) else 1L
hi <- if(length(args)>=3L) as.integer(args[3]) else 200L
stopifnot(1L<=lo,lo<=hi,hi<=200L)
for(i in seq.int(lo,hi)){
  f<-file.path(out,sprintf("rep_%03d.json",i))
  if(file.exists(f)) stop("Choose an output directory without that replication: ",f)
  job<-list(T=600L,jp=3L,dgp=2L,seed=731230000L+i)
  truth<-c(150L,300L,450L)
  a<-gen(job,truth)
  stopifnot(identical(as.integer(a$breaks),truth),
            identical(as.integer(a$support),c(15L,29L,44L,58L,73:80)))
  rm(list=ls(score_cache),envir=score_cache)
  z<-fit_A(a)
  ans<-list(rep=i,seed=job$seed,breaks=as.integer(z$fit$breaks),
            first_regime_selected=as.integer(z$fit$regimes[[1]]$selected))
  tmp<-tempfile(tmpdir=out); write_json(ans,tmp,auto_unbox=TRUE,digits=17)
  stopifnot(file.rename(tmp,f))
}
