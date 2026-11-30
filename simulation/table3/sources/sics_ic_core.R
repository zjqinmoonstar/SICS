# Development component. OLS includes an unpenalized intercept by centering.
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
new_sics <- function(y,X,d) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 stopifnot(nrow(X)==n,p<n,d>=1,d<=p,d==as.integer(d),all(is.finite(c(y,X))))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-');sc<-sqrt(colSums(xc^2))
 if(sum(yc^2)==0 || any(sc==0))stop('SICS degenerate sample')
 z<-sweep(xc,2,sc,'/');s<-svd(z)
 if(min(s$d)<=max(n,p)*.Machine$double.eps*max(s$d))stop('SICS rank failure')
 b<-drop(s$v%*%(crossprod(s$u,yc)/s$d));iv<-rowSums(sweep(s$v,2,s$d,'/')^2)
 gain<-b^2/iv;rss<-sum((yc-z%*%b)^2)
 list(selected=sort(order(-gain,seq_len(p))[seq_len(d)]),cc=1-(rss+gain)/sum(yc^2))
}
new_segment_rss <- function(y,X,breaks) {
 pts<-c(1L,sort(breaks),length(y)+1L)
 sum(vapply(seq_len(length(pts)-1L),function(i){ix<-seq.int(pts[i],pts[i+1L]-1L);new_ols(y[ix],X[ix,,drop=FALSE])$rss},numeric(1)))
}
new_delete <- function(initial,objective) {
 kept<-sort(initial);val<-objective(kept);if(!is.finite(val))stop('Initial IC infeasible')
 path<-list(list(kept=kept,ic=val))
 while(length(kept)) {
  v<-vapply(seq_along(kept),function(j)objective(kept[-j]),numeric(1));j<-which.min(v)
  if(!is.finite(v[j]) || v[j]>val)break
  kept<-kept[-j];val<-v[j];path[[length(path)+1L]]<-list(kept=kept,ic=val)
 }
 list(kept=kept,path=path)
}
new_two_ic <- function(y,X,selected,breaks,omega1,omega2) {
 stopifnot(is.finite(omega1),omega1>=0,is.function(omega2))
 z<-X[,selected,drop=FALSE]
 bp<-new_delete(breaks,function(b)new_segment_rss(y,z,b)+length(b)*omega1)
 pts<-c(1L,bp$kept,length(y)+1L)
 regimes<-lapply(seq_len(length(pts)-1L),function(i){
  ix<-seq.int(pts[i],pts[i+1L]-1L);pen<-omega2(length(ix));stopifnot(is.finite(pen),pen>=0)
  vs<-new_delete(selected,function(g)new_ols(y[ix],X[ix,g,drop=FALSE])$rss+length(g)*pen)
  list(selected=vs$kept,fit=new_ols(y[ix],X[ix,vs$kept,drop=FALSE]),path=vs$path,penalty=pen)
 })
 list(breaks=bp$kept,break_path=bp$path,regimes=regimes)
}
