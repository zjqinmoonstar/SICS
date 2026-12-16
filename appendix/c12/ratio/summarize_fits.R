a<-commandArgs(TRUE)
stopifnot(length(a)==1L)
paths<-file.path(a[1],sprintf("%03d.json",1:200))
stopifnot(all(file.exists(paths)))
x<-lapply(paths,jsonlite::fromJSON,simplifyVector=FALSE)
stopifnot(identical(vapply(x,function(z) as.integer(z$rep),integer(1)),1:200))
stopifnot(all(vapply(x,function(z)identical(z$design,x[[1]]$design),logical(1))))
for(arm in c("ratio","no_ratio")){
 z<-lapply(x,function(w){stopifnot(isTRUE(w$ok));w$arms[[arm]]})
 stopifnot(all(vapply(z,function(w)isTRUE(w$audit_pass)&&identical(w$IC1,FALSE)&&identical(w$IC2,FALSE)&&identical(w$PCE,w$m==2L),logical(1))))
 p<-sum(vapply(z,function(w)w$PCE,logical(1)))
 print(data.frame(arm=arm,n=length(z),correct=p,PCE=p/length(z)),row.names=FALSE)
}
