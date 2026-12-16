new_m024_hash <- function(p)digest::digest(file=p,algo="sha256")
new_m024_write <- function(p,x){stopifnot(!file.exists(p));saveRDS(list(payload=x,sha256=digest::digest(x,algo="sha256")),p);invisible(new_m024_read(p))}
new_m024_read <- function(p){e<-readRDS(p);stopifnot(identical(e$sha256,digest::digest(e$payload,algo="sha256")));e$payload}
new_m024_scores <- function(X,y) {
  Z<-scale(X);v<-as.numeric(scale(y));n<-nrow(Z);p<-ncol(Z);a<-svd(Z)
  u<-as.numeric(crossprod(a$u,v));ev<-a$d^2/(n-1);q<-a$d*u/(n-1)
  b<-as.numeric(a$v%*%(u/a$d));diagH<-as.numeric(a$v^2%*%(1/ev))
  original<-sum(u^2)/(n-1)-b^2/diagH
  ginv<-original;ranks<-rep(p-1L,p);sufficient<-min(ev)>max(ev)*sqrt(.Machine$double.eps)
  if(!sufficient) {
    S<-crossprod(Z)/(n-1);cc<-as.numeric(crossprod(Z,v)/(n-1))
    for(i in 1:p){ix<-setdiff(1:p,i);e<-eigen(S[ix,ix],symmetric=TRUE);keep<-e$values>max(e$values)*sqrt(.Machine$double.eps);qq<-as.numeric(crossprod(e$vectors,cc[ix]));ginv[i]<-sum(qq[keep]^2/e$values[keep]);ranks[i]<-sum(keep)}
  }
  lambda<-c(1e-4,1e-3,.01,.1,1)
  ridge<-vapply(lambda,function(l){w<-1/(ev+l);bb<-as.numeric(a$v%*%(q*w));hh<-as.numeric(a$v^2%*%w);(sum(q^2*w)-bb^2/hh)/(1+l)},numeric(p))
  scores<-cbind(cancor=original,ginv=ginv,ridge);colnames(scores)<-c("cancor","ginv",paste0("ridge_",lambda))
  stopifnot(all(is.finite(scores)))
  list(scores=scores,ranks=ranks,
    singular_values=a$d,condition=max(a$d)/min(a$d),full_rank_sufficient=sufficient)
}
new_m024_reference <- function(X,y) {
  n<-nrow(X);p<-ncol(X);Z<-sweep(X,2,colMeans(X));Z<-sweep(Z,2,sqrt(colSums(Z^2)/(n-1)),"/")
  v<-y-mean(y);v<-v/sqrt(sum(v^2)/(n-1));qrZ<-qr(Z,tol=1e-7,LAPACK=FALSE);stopifnot(qrZ$rank==p)
  beta<-as.numeric(qr.coef(qrZ,v));Ri<-backsolve(qr.R(qrZ),diag(p));hh<-numeric(p);hh[qrZ$pivot]<-rowSums(Ri^2)*(n-1)
  original<-1-sum(qr.resid(qrZ,v)^2)/(n-1)-beta^2/hh
  S<-crossprod(Z)/(n-1);cc<-as.numeric(crossprod(Z,v)/(n-1));eig<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
  ginv<-original;rank<-rep(p-1,p)
  if(min(eig)<=max(eig)*sqrt(.Machine$double.eps)) {
    for(i in 1:p){d<-svd(Z[,-i,drop=FALSE],nv=0);keep<-d$d^2>max(d$d^2)*sqrt(.Machine$double.eps);ginv[i]<-sum(crossprod(d$u[,keep,drop=FALSE],v)^2)/(n-1);rank[i]<-sum(keep)}
  }
  ridge<-vapply(c(1e-4,1e-3,.01,.1,1),function(l){H<-chol2inv(chol(S+diag(l,p)));b<-as.numeric(H%*%cc);(sum(cc*b)-b^2/diag(H))/(1+l)},numeric(p))
  list(scores=cbind(original,ginv,ridge),rank=rank)
}
