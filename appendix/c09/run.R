argv<-commandArgs(TRUE)
stopifnot(length(argv)==3L)
localdir<-normalizePath(argv[1]);base<-normalizePath(file.path(localdir,"..","c07"))
id<-as.integer(argv[2]);stopifnot(id%in%1:1400)
source(file.path(localdir,"joint_core.R"))
source(file.path(localdir,"original_config.R"))
source(file.path(localdir,"original_dgp.R"))
library(digest)
out<-argv[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
cfg<-m13_config();scenario<-cfg$scenarios[(id-1)%%7+1];rep<-(id-1)%/%7+1
dest<-file.path(out,sprintf('full_%05d.rds',id));stopifnot(!file.exists(dest));st<-Sys.time();dat<-NULL;a<-NULL
ans<-tryCatch({dat<-m13_generate(1L,scenario,1L,rep,cfg);stopifnot(dat$breaks==301L,length(dat$y)==600L);sha<-digest(dat,algo='sha256');a<-fit_A(dat);stopifnot(a$hcv$a1%in%1:10,sha==digest(dat,algo='sha256'));bp<-a$fit$breaks;hd<-if(length(bp))100/600*max(abs(bp-301),min(abs(bp-301)))else NA_real_;list(ok=TRUE,id=id,scenario=scenario,rep=rep,seed=dat$seed,mhat=length(bp),PCE=as.integer(length(bp)==1),HD100=hd,zero=as.integer(length(bp)==0),a1=a$hcv$a1,input_sha=sha)},error=function(e)list(ok=FALSE,id=id,scenario=scenario,rep=rep,error=conditionMessage(e)))
ans$elapsed<-as.numeric(difftime(Sys.time(),st,units='secs'));saveRDS(list(job=list(id=id,round=1L,scenario=scenario),data=dat,result=a,record=ans),paste0(dest,'.tmp'));stopifnot(file.rename(paste0(dest,'.tmp'),dest));write_json(ans,file.path(out,sprintf('job_%05d.json',id)),auto_unbox=TRUE,pretty=TRUE,digits=17,na='null');if(!ans$ok)quit(status=1)
