here<-"SICS/review_code/development/Major06_dgrid_20261010";out<-"SICS/review_code/results/Major06_dgrid_20261010";oldout<-"SICS/review_code/results/Major06_T500_min079_20260922"
hashes<-vapply(c("frozen_functions.R","confirm.R"),function(f)digest::digest(file=file.path(here,f),algo="sha256"),character(1))
rows<-list();maxerr<-0;oldscoreerr<-0
for(kind in c("Background","Surrogate"))for(rho in c(0,.5,.9,.95)){
 id<-paste(kind,rho,sep="_")
 records<-list();olds<-list()
 for(b in 1:10){name<-sprintf("confirm_%s_batch%02d.rds",id,b);obj<-readRDS(file.path(out,name));stopifnot(identical(obj$hashes,hashes));records<-c(records,obj$records);olds<-c(olds,readRDS(file.path(oldout,name))$records)}
 for(r in 1:200){v<-records[[r]];stopifnot(v$seed==2026190000L+r,identical(v$data_hash,olds[[r]]$data_hash),identical(v$target_path,c(1,.5)))
  oldscoreerr<-max(oldscoreerr,max(abs(v$cc-olds[[r]]$cc)));maxerr<-max(maxerr,v$max_difference)
  for(j in 1:3){d<-c(12L,18L,24L)[j];stopifnot(identical(sort(order(v$cc,1:80)[seq_len(d)]),v$selected[[j]]),v$target[j]==as.integer(9L%in%v$selected[[j]]))}
  stopifnot(all(diff(v$target)>=0))
 }
 for(j in 1:3){target<-mean(vapply(records,function(v)v$target[j],integer(1)));rows[[length(rows)+1]]<-data.frame(design=kind,rho=rho,n=200,T=500,C=j+1,d=c(12,18,24)[j],target=target,mcse=sqrt(target*(1-target)/200))}
}
stopifnot(oldscoreerr<1e-12);tab<-do.call(rbind,rows);write.csv(tab,file.path(out,"summary.csv"),row.names=FALSE)
print(tab);cat("PASS:1600 regenerated samples;4800 selections;all original data hashes identical;max cancor difference from old",oldscoreerr,";max SVD score discrepancy",maxerr,"\n")
