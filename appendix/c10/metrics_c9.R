metrics_c9<-function(dat,a){
 p<-ncol(dat$X);T<-length(dat$y);f<-a$fit;bp<-sort(as.integer(f$breaks));tb<-sort(as.integer(dat$breaks));m<-length(bp);m0<-length(tb)
 stopifnot(length(f$regimes)==m+1L,all(diff(bp)>0),all(bp>1L),all(bp<=T))
 screen<-as.integer(a$path$selected);support<-which(colSums(dat$truth!=0)>0)
 stopifnot(length(support)>0L,!anyDuplicated(screen),all(screen>=1L&screen<=p))
 if(!is.null(f$screen))stopifnot(setequal(screen,f$screen))
 cr<-length(intersect(screen,support))/length(support);stopifnot(cr>=0,cr<=1)
 err<-NA_real_
 if(m==m0){
  pt<-c(1L,tb,T+1L);err<-0
  for(k in seq_len(m0+1L)){
   truth<-dat$truth[pt[k],]; ix<-pt[k]:(pt[k+1]-1L)
   stopifnot(max(abs(sweep(dat$truth[ix,,drop=FALSE],2,truth,'-')))<1e-12)
   rr<-f$regimes[[k]];sel<-as.integer(rr$selected);beta<-as.numeric(rr$fit$beta)
   stopifnot(length(sel)==length(beta),!anyDuplicated(sel),all(sel>=1L&sel<=p),all(is.finite(beta)))
   bh<-numeric(p);bh[sel]<-beta;err<-err+sum((bh-truth)^2)
  }
 }
 hd<-if(m>0L&&m0>0L)100/T*max(vapply(bp,function(t)min(abs(t-tb)),numeric(1)),vapply(tb,function(t)min(abs(t-bp)),numeric(1))) else NA_real_
 list(CR=cr,PCE=as.integer(m==m0),mhat=m,m0=m0,zero_break=as.integer(m==0),HD100_nonempty=hd,regime_SSE_correct=err,screen=screen,support=support,breaks=bp)
}
