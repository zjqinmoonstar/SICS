# Rscript summarize.R RESULTS_DIR
argv <- commandArgs(TRUE)
stopifnot(length(argv)==1L)
files <- list.files(argv[1L],pattern="[.]json$",full.names=TRUE)
rows <- lapply(files,jsonlite::fromJSON,simplifyVector=FALSE)
stopifnot(length(rows)==200L,all(vapply(rows,function(x)isTRUE(x$ok),logical(1))),
          setequal(vapply(rows,function(x)as.integer(x$replication),integer(1)),1:200),
          all(vapply(rows,function(x)x$T==600L,logical(1))))
arms <- c("A","BSR3")
print(do.call(rbind,lapply(arms,function(arm){
  z <- lapply(rows,`[[`,arm)
  h <- vapply(z,function(x)if(isTRUE(x$HD_infinite))Inf else x$HD100,numeric(1))
  data.frame(arm=arm,PCE_percent=100*mean(vapply(z,`[[`,logical(1),"PCE")),
             HD100=mean(h[is.finite(h)]),infinite_HD=sum(!is.finite(h)),
             URMSE=sqrt(mean(vapply(z,`[[`,numeric(1),"path_mse"))))
})),row.names=FALSE)
