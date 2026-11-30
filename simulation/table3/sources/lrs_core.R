# Development implementation: no production entry point or legacy sourcing.
# A break b denotes the first row of the next segment; local rows [b-h,b+h).
lrs_select_scores <- function(centers, scores, h, M) {
  stopifnot(length(centers)==length(scores), length(h)==1L, h>=1L,
            h==as.integer(h), M>=1L, M==as.integer(M),
            !anyDuplicated(centers), all(is.finite(scores)))
  o<-order(centers); centers<-as.integer(centers[o]);scores<-scores[o]
  chosen<-integer(); available<-rep(TRUE,length(centers))
  for(k in seq_len(M)) {
    ix<-which(available)
    if(!length(ix))return(list(ok=FALSE,reason='budget_exhausted',order=chosen,
                               requested=M,achieved=length(chosen)))
    # Exact maximum; exact ties select earliest original time index.
    j<-ix[which.max(scores[ix])]; b<-centers[j]; chosen<-c(chosen,b)
    available[abs(centers-b)<h]<-FALSE
  }
  list(ok=TRUE,breaks=sort(chosen),order=chosen,requested=M,achieved=M)
}
lrs_candidates <- function(y,X,h,M) {
  X<-as.matrix(X); n<-length(y); p<-ncol(X)
  stopifnot(nrow(X)==n,all(is.finite(y)),all(is.finite(X)),
            h>=1L,h==as.integer(h),M>=1L,M==as.integer(M))
  if(2*h>n || 2*h<=p+1L)return(list(ok=FALSE,reason='local_sample_size'))
  centers<-seq.int(h+1L,n+1L-h);scores<-numeric(length(centers))
  for(j in seq_along(centers)) {
    b<-centers[j]; ix<-seq.int(b-h,b+h-1L)
    z<-cbind(1,X[ix,,drop=FALSE]); norms<-sqrt(colSums(z^2))
    if(any(norms==0))return(list(ok=FALSE,reason='local_rank',center=b))
    # Column scaling changes conditioning, not the fitted OLS subspace.
    z<-sweep(z,2,norms,'/'); tol<-max(dim(z))*.Machine$double.eps
    q<-qr(z,tol=tol,LAPACK=FALSE)
    if(q$rank<ncol(z))return(list(ok=FALSE,reason='local_rank',center=b))
    scores[j]<-sum(qr.resid(q,y[ix])^2)
  }
  ans<-lrs_select_scores(centers,scores,h,M)
  ans$centers<-centers;ans$scores<-scores;ans
}
