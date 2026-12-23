new_ols <- function(y,X) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 if(nrow(X)!=n || n<=p+1L || any(!is.finite(c(y,X))))return(list(ok=FALSE,rss=Inf,reason='sample'))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-')
 if(!p)return(list(ok=TRUE,rss=sum(yc^2),beta=numeric(),intercept=mean(y)))
 sc<-sqrt(colSums(xc^2));if(any(sc==0))return(list(ok=FALSE,rss=Inf,reason='rank'))
 z<-sweep(xc,2,sc,'/');q<-qr(z,tol=max(n,p)*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<p)return(list(ok=FALSE,rss=Inf,reason='rank'))
 b<-drop(qr.coef(q,yc))/sc
 list(ok=TRUE,rss=sum(qr.resid(q,yc)^2),beta=b,intercept=mean(y)-sum(colMeans(X)*b))
}

m14_refine <- function(y,X,prefix) {
 b0<-b<-sort(as.integer(prefix$breaks));d<-length(prefix$screen)
 L<-3L*(d+1L);h<-as.integer(prefix$actual$h);pts<-c(1L,b,length(y)+1L)
 g<-sort(unique(as.integer(prefix$objective_screen)));stopifnot(all(g%in%prefix$screen))
 ans<-list(objective_screen=g,breaks=b,initial=b0,L=L,radius=h,status='no_break',sweeps=0L)
 if(!length(b))return(ans)

 if(any(diff(pts)<L)){ans$status<-'skipped_initial_short_segment';return(ans)}
 z<-X[,g,drop=FALSE]
 rss<-function(lo,hi) {
  fit<-new_ols(y[seq.int(lo,hi-1L)],z[seq.int(lo,hi-1L),,drop=FALSE])
  if(!isTRUE(fit$ok)||!is.finite(fit$rss))Inf else fit$rss
 }
 initial_rss<-sum(vapply(seq_len(length(pts)-1L),function(i)rss(pts[i],pts[i+1L]),numeric(1)))
 if(!is.finite(initial_rss))stop('REFINEMENT_INITIAL_OLS_INVALID')
 ans$initial_rss<-initial_rss;ans$status<-'max_sweeps'
 for(sweep in 1:5){old<-b
  for(j in seq_along(b)){
   left<-if(j==1L)1L else b[j-1L];right<-if(j==length(b))length(y)+1L else b[j+1L]
   lo<-max(left+L,b0[j]-h);hi<-min(right-L,b0[j]+h)
   if(lo>hi)stop('REFINEMENT_EMPTY_WINDOW_INVARIANT')
   options<-seq.int(lo,hi)
   vals<-vapply(options,function(s)rss(left,s)+rss(s,right),numeric(1))
   cur<-match(b[j],options);stopifnot(!is.na(cur),is.finite(vals[cur]))
   k<-which.min(vals);before<-b[j]

   if(is.finite(vals[k])&&vals[k]<vals[cur])b[j]<-options[k]

  }
  ans$sweeps<-sweep
  if(identical(b,old)){ans$status<-'unchanged_sweep';break}
 }
 ans$breaks<-b;pts<-c(1L,b,length(y)+1L)
 ans$final_rss<-sum(vapply(seq_len(length(pts)-1L),function(i)rss(pts[i],pts[i+1L]),numeric(1)))
 stopifnot(length(b)==length(b0),all(abs(b-b0)<=h),all(diff(pts)>=L))
 ans
}
