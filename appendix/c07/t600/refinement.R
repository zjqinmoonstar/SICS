# R06 + bounded stable date refinement (BSR3). Definitions only.
m14_refine <- function(y,X,prefix) {
 b0<-b<-sort(as.integer(prefix$breaks));d<-length(prefix$screen)
 L<-3L*(d+1L);h<-as.integer(prefix$actual$h);pts<-c(1L,b,length(y)+1L)
 g<-sort(unique(as.integer(prefix$objective_screen)));stopifnot(all(g%in%prefix$screen))
 ans<-list(objective_screen=g,breaks=b,initial=b0,L=L,radius=h,trace=list(),status='no_break',sweeps=0L)
 if(!length(b))return(ans)
 # An unsafe initial partition is retained, labelled, and never excluded.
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
   # Exact ties among strictly improving minima: earliest index.
   # If current is itself a minimizer, retain it, avoiding zero-gain cycling.
   if(is.finite(vals[k])&&vals[k]<vals[cur])b[j]<-options[k]
   ans$trace[[length(ans$trace)+1L]]<-list(sweep=sweep,j=j,left=left,right=right,
     options=options,rss=vals,old=before,new=b[j])
  }
  ans$sweeps<-sweep
  if(identical(b,old)){ans$status<-'unchanged_sweep';break}
 }
 ans$breaks<-b;pts<-c(1L,b,length(y)+1L)
 ans$final_rss<-sum(vapply(seq_len(length(pts)-1L),function(i)rss(pts[i],pts[i+1L]),numeric(1)))
 stopifnot(length(b)==length(b0),all(abs(b-b0)<=h),all(diff(pts)>=L))
 ans
}
m14_prefix <- function(y,X) {
 stopifnot(length(y)==nrow(X),all(is.finite(y)),all(is.finite(X)))
 s1<-screen30(y,X)
 s2<-stage30(y,X,grid30(length(y),ncol(X),s1$d),s1$d,2L)
 pre<-prefix42(y,X,s2$parameter,NULL)
 list(stage1=s1,stage2=s2,prefix=pre)
}
m14_finish <- function(y,X,prefix) {
 cv<-reference_cv(y,X,prefix) # Explicit R06 grid, never common.R default.
 fit<-final32(y,X,list(prefix=prefix,stage3=cv))
 list(fit=fit,stage3=cv)
}
