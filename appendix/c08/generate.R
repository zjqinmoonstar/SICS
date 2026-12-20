a<-commandArgs(TRUE)
stopifnot(length(a)==3L)
root<-normalizePath(a[1]);out<-a[2];ids<-as.integer(strsplit(a[3],",",fixed=TRUE)[[1]])
source(file.path(root,"R","scheme_A.R"))
jobs<-jsonlite::fromJSON(file.path(root,"appendix/c08/normalized/JOBS.json"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
for(id in ids){
 j<-jobs[jobs$id==id,];stopifnot(nrow(j)==1L)
 d<-sics_generate(sics_config(T=500L,pz=30L,pw=30L,rF=6L,y_scale=j$scale),j$seed)
 h<-digest::digest(list(y=d$y,X=d$X,truth=d$truth),algo="sha256")
 f<-file.path(out,sprintf("full_%05d.rds",id));stopifnot(!file.exists(f))
 saveRDS(list(data=d,sha=h,id=id),f);cat(id,h,"\n")
}
