# Usage: Rscript configure.R OUTPUT_DIRECTORY [FIRST_REP LAST_REP]
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(1L,3L))
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1L]),winslash="/"))
root<-path.expand(args[1L]);dir.create(root,recursive=TRUE,showWarnings=FALSE)
root<-normalizePath(root,winslash="/");stopifnot(root!=here)
at<-if(length(args)==3L)as.integer(args[2:3]) else c(1L,200L)
stopifnot(all(is.finite(at)),at[1L]>=1L,at[2L]<=200L,at[1L]<=at[2L])
files<-c("core.R","worker.R","generate_inputs.R",
         "tx_source.R","lb_dp.R","lb_dp.cpp","fit_worker.py","qs_gfl.py","qs_gfl_newton.py")
targets<-file.path(root,files);stopifnot(!any(file.exists(targets)))
stopifnot(all(file.copy(file.path(here,files),root)))
dir.create(file.path(root,"inputs"));dir.create(file.path(root,"results"))
p<-list(id="p32_z20_w12",zscale=2,rho=.8,wcoef=c(.25,.5),reps=diff(at)+1L,T=600L,pz=20L,pw=12L,
       breaks=301L,seed_base=171014000L,rep_start=at[1L],rep_end=at[2L])
jsonlite::write_json(p,file.path(root,"PROTOCOL.json"),pretty=TRUE,auto_unbox=TRUE,digits=17)
hashes<-setNames(lapply(targets,function(f)digest::digest(file=f,algo="sha256")),files)
jsonlite::write_json(list(files=hashes),file.path(root,"SOURCE_FREEZE.json"),pretty=TRUE,auto_unbox=TRUE)
