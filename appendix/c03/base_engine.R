# Standardized deletion scores for the reported pooled and blockwise SICS.
blockdev_loss <- function(X,Y,tolerance=1e-10) {
  xc <- sweep(X,2,colMeans(X),"-")
  scales <- sqrt(colSums(xc^2));stopifnot(all(scales>.Machine$double.eps))
  xs <- sweep(xc,2,scales,"/")
  sv <- svd(xs,nu=ncol(X),nv=ncol(X))
  stopifnot(min(sv$d)>tolerance*max(sv$d))
  yc <- sweep(Y,2,colMeans(Y),"-"); tss <- colSums(yc^2)
  b <- sv$v%*%sweep(crossprod(sv$u,yc),1,sv$d,"/")
  invdiag <- rowSums(sweep(sv$v,2,sv$d,"/")^2)
  sweep(sweep(b^2,1,invdiag,"/"),2,tss,"/")
}
