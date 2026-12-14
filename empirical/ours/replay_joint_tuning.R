args <- commandArgs(TRUE)
stopifnot(length(args)>=2L)
root <- normalizePath('empirical/ours')
snap <- file.path(root,'base'); base <- file.path(snap,'ours_drop17_branch')
INCLUDE_INTERCEPT <- FALSE
source(file.path(snap,'calendar_core.R')); source(file.path(base,'drop17_pairs.R'))
source(file.path(base,'ours_adapter.R')); source(file.path(root,'no_ic1','joint_core_noIC1.R'))
data <- read_calendar(args[1])
meta <- read.csv(file.path(root,'fixed_theta_eta075.csv'))
warm <- read.csv(file.path(root,'screen_dimensions_eta050.csv'))
ids <- as.integer(strsplit(args[2],',',fixed=TRUE)[[1]])
for (i in ids){
 e<-meta[match(i,meta$i),]; w<-warm[match(i,warm$i),]
 stopifnot(!is.na(e$i),!is.na(w$i))
 p<-make_ours_drop17_pairs(data,e$target,e$h)
 stopifnot(length(p$y)==w$n)
 RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(as.integer(e$seed))
 outer<-c(fold30(length(p$y),5L),fold30(length(p$y),10L))
 dims<-as.integer(unlist(w[paste0('fold',seq_along(outer),'_d')]))
 screen30<-function(y,X){
    if(length(y)==length(p$y)){stopifnot(identical(y,p$y),identical(X,p$x));return(list(d=as.integer(w$full_d)))}
    k<-which(vapply(outer,function(f)identical(y,p$y[f$train])&&identical(X,p$x[f$train,,drop=FALSE]),logical(1)))
    stopifnot(length(k)>0L)
    list(d=dims[k[1]])
 }
 hcv<-select_joint(p$y,p$x,list(d=as.integer(w$full_d)))
 theta<-c(hcv$ah,hcv$Ch,hcv$a1)
 expected<-c(e$ah,e$Ch,e$a1)
 stopifnot(isTRUE(all.equal(theta,expected,tolerance=1e-12)))
 print(data.frame(id=i,origin=e$origin,h=e$h,ah=hcv$ah,Ch=hcv$Ch,a1=hcv$a1))
}
