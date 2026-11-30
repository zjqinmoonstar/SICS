args <- commandArgs(TRUE)
base <- args[1]
source(file.path(base,"joint_core.R"))
g <- new.env(); sys.source(file.path(base,"generator.R"),g)
jobs <- fromJSON(file.path(base,"JOBS.json"))
jobs<-jobs[jobs$T==600 & jobs$jp==3 & jobs$dgp==2,]
jobs<-jobs[order(jobs$rep),]
stopifnot(nrow(jobs)==200,identical(as.integer(jobs$rep),1:200))
old <- fromJSON(file.path(base,'SOURCE_AUDIT.json'))$figure3$records
gen<-function(job, bp){
 T<-job$T; pz<-as.integer(floor((job$jp+1)*T^.45)+1L);rf<-as.integer(floor((job$jp+3)*log(T))+1L);K<-job$dgp+2L
 v<-g$codex_generate(g$codex_config(T=T,pz=pz,pw=pz,rF=rf,breaks=as.integer(bp)),job$seed)
 target<-floor(2*pz/5)+1L;seg<-findInterval(1:T,v$breaks)+1L;before<-rep(c(-.5,1),length.out=K)[seg];after<-rep(c(.5,1),length.out=K)[seg]
 stopifnot(identical(as.numeric(v$truth[,target]),before))
 v$y<-v$y+v$X[,target]*(after-before);v$truth[,target]<-after
 v
}
ids<-if(args[2]=='baseline')as.integer(args[3])else seq(as.integer(args[2]),as.integer(args[3]))
for(i in ids){
 job<-jobs[i,]; id<-job$id; baseline<-args[2]=='baseline'
 dest <- file.path(base,'results',if(baseline)sprintf('baseline_%03d.json',i)else sprintf('rep_%03d.json',i))
 if(file.exists(dest))next
 begun<-Sys.time()
 ans<-tryCatch({
   truth<-if(baseline)c(151L,301L,451L)else c(150L,300L,450L)
   a<-gen(job,truth); stopifnot(identical(as.integer(a$breaks),truth),identical(as.integer(a$support),c(15L,29L,44L,58L,73:80)))
   # Paired DGP check: identical predictor/noise paths; only y/true beta rows at the three moved regime starts can change.
   other<-gen(job,c(151L,301L,451L))
   n<-length(a$y); stopifnot(n==600,ncol(a$X)==144,identical(a$X,other$X))
   changed<-which(rowSums(abs(a$truth-other$truth))>0)
   if(!baseline){stopifnot(identical(as.integer(changed),truth),identical(a$y[-truth],other$y[-truth]))}
   sha0<-digest::digest(list(other$y,other$X,other$truth),algo='sha256')
   expected<-old$input_sha[match(id,old$id)]
   stopifnot(length(expected)==1L,!is.na(expected))
   rm(list=ls(score_cache),envir=score_cache)
   z<-fit_A(a); fit<-z$fit
   list(ok=TRUE,id=id,rep=i,seed=job$seed,truth_breaks=truth,pz=ncol(a$X)/2,pw=ncol(a$X)/2,rF=as.integer(floor((job$jp+3)*log(n))+1L),truth_support=a$support,old_sha_match=sha0==expected,
   input_sha=digest::digest(list(a$y,a$X,a$truth),algo='sha256'),breaks=as.integer(fit$breaks),
   first_regime_selected=as.integer(fit$regimes[[1]]$selected),screen=z$path$selected,h=z$path$h,d=z$screen$d,
   ah=z$hcv$ah,Ch=z$hcv$Ch,a1=z$hcv$a1,a2=z$a2cv$a2,before=z$before,
   independent_IC1_verified=TRUE,R=R.version.string)
 },error=function(e)list(ok=FALSE,id=id,rep=i,error=conditionMessage(e)))
 ans$elapsed<-as.numeric(difftime(Sys.time(),begun,units='secs'))
 write_json(ans,paste0(dest,'.tmp'),auto_unbox=TRUE,digits=17);stopifnot(file.rename(paste0(dest,'.tmp'),dest))
 cat(i,ans$ok,ans$elapsed,if(ans$ok)ans$old_sha_match else ans$error,'\n');flush.console()
}

