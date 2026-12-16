# Usage: Rscript summarize.R OUTPUT_DIRECTORY
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out <- args[1L]; rows <- list()
for(kind in c("Background","Surrogate")) for(i in 1:4) {
  v <- read.csv(file.path(out,sprintf("%s_%d.csv",kind,i)))
  rho <- c(0,.5,.9,.95)[i]
  stopifnot(nrow(v)>0L,all(v$design==kind),all(v$rho==rho),all(v$d==18L),
            identical(v$replication,seq_len(nrow(v))),all(v$seed==2026190000L+v$replication),
            all(v$target%in%c(0L,1L)))
  p <- mean(v$target)
  rows[[length(rows)+1L]] <- data.frame(design=kind,rho=rho,n=nrow(v),T=500L,d=18L,
                                       target=p,mcse=sqrt(p*(1-p)/nrow(v)))
}
tab <- do.call(rbind,rows)
dest <- file.path(out,"summary.csv")
stopifnot(!file.exists(dest))
write.csv(tab,dest,row.names=FALSE)
print(tab)
