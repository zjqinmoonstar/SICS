# Usage: Rscript summarize.R RUN_DIRECTORY OUTPUT_CSV
args<-commandArgs(TRUE);stopifnot(length(args)==2L,!file.exists(args[2L]))
root<-normalizePath(args[1L],winslash="/")
manifest<-jsonlite::fromJSON(file.path(root,"INPUT_MANIFEST.json"),simplifyVector=FALSE)
methods<-c("A","TX","SICS_BP","DP","Fusion")
rows<-lapply(methods,function(method){
  fit_name<-if(method%in%c("A","SICS_BP")) "A_BP" else method
  z<-vapply(manifest$inputs,function(entry){
    p<-file.path(root,entry$path);d<-readRDS(p)$payload
    stopifnot(digest::digest(file=p,algo="sha256")==entry$sha)
    file<-file.path(root,"results",sprintf("break_%s_%03d.rds",fit_name,as.integer(entry$rep)))
    o<-readRDS(file);stopifnot(o$answer$ok,o$input_sha256==entry$sha)
    f<-o$answer$fits[[method]];stopifnot(identical(dim(f$path),dim(d$truth)),all(is.finite(f$path)),length(d$breaks)==1L)
    c(PCE=as.numeric(length(f$breaks)==1L),
      SSE=if(length(f$breaks)==1L)sum((f$path[c(1L,f$breaks),,drop=FALSE]-d$truth[c(1L,d$breaks),,drop=FALSE])^2) else NA_real_)
  },numeric(2))
  data.frame(method=method,n=ncol(z),PCE=100*mean(z[1L,]),RMSE=if(any(is.finite(z[2L,])))sqrt(mean(z[2L,],na.rm=TRUE)) else NA_real_)
})
write.csv(do.call(rbind,rows),args[2L],row.names=FALSE)