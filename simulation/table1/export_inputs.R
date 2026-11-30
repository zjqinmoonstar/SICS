args<-commandArgs(TRUE);base<-args[1];library(jsonlite);library(digest)
gen<-new.env();sys.source(file.path(base,'generator.R'),gen)
jobs<-fromJSON(file.path(base,'EXPORT_JOBS.json'));expected<-fromJSON(file.path(base,'EXPECTED_INPUT_SHA.json'))
dir.create(file.path(base,'inputs'),showWarnings=FALSE);records<-list()
for(k in seq_len(nrow(jobs))){
 job<-jobs[k,];T<-job$T;pz<-as.integer(floor((job$jp+1)*T^.45)+1L);rf<-as.integer(floor((job$jp+3)*log(T))+1L);K<-job$dgp+2L
 truth_breaks<-as.integer(floor(T*(1:(K-1))/K))+1L
 dat<-gen$codex_generate(gen$codex_config(T=T,pz=pz,pw=pz,rF=rf,breaks=truth_breaks),job$seed)
 target<-floor(2*pz/5)+1L;seg<-findInterval(1:T,dat$breaks)+1L;before<-rep(c(-.5,1),length.out=K)[seg];after<-rep(c(.5,1),length.out=K)[seg]
 stopifnot(identical(as.numeric(dat$truth[,target]),before));dat$y<-dat$y+dat$X[,target]*(after-before);dat$truth[,target]<-after
 sha<-digest(list(dat$y,dat$X,dat$truth),algo='sha256');stopifnot(sha==expected[[as.character(job$id)]])
 dest<-file.path(base,'inputs',sprintf('input_%05d.rds',job$id));stopifnot(!file.exists(dest));saveRDS(dat,dest)
 records[[k]]<-list(id=job$id,input_sha=sha,bytes=file.info(dest)$size);if(k%%100L==0L)cat(k,'/',nrow(jobs),'\n')
}
write_json(list(passed=TRUE,count=length(records),records=records,R=R.version.string,session=capture.output(sessionInfo()),scope='Recreated only on original host/runtime, all y/X/truth digests exactly equal archived A input digests; no model refitting'),file.path(base,'INPUT_EXPORT.json'),auto_unbox=TRUE,digits=17)
