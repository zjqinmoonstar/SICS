r06_path<-function(f,n,p){
 B<-matrix(0,n,p);intercepts<-numeric(n);pts<-c(1L,f$breaks,n+1L)
 for(k in seq_along(f$regimes)){r<-f$regimes[[k]];ix<-seq.int(pts[k],pts[k+1]-1L);if(length(r$selected))B[ix,r$selected]<-matrix(rep(r$fit$beta,each=length(ix)),nrow=length(ix));intercepts[ix]<-r$fit$intercept}
 list(path=B,intercepts=intercepts,breaks=f$breaks,screen=f$screen)
}
lasso_kkt<-function(X,y,fit){
 beta<-as.matrix(fit$beta);res<-y-matrix(fit$a0,nrow(X),length(fit$a0),byrow=TRUE)-X%*%beta
 sc<-sqrt(colMeans(sweep(X,2,colMeans(X),'-')^2));grad<-crossprod(sweep(sweep(X,2,colMeans(X),'-'),2,sc,'/'),res)/length(y)
 pen<-matrix(fit$lambda,ncol(X),length(fit$lambda),byrow=TRUE);viol<-ifelse(beta!=0,abs(grad-pen*sign(beta)),pmax(abs(grad)-pen,0));v<-max(c(abs(colMeans(res)),viol/pmax(1,abs(grad),pen)))
 stopifnot(fit$jerr==0,v<=1e-6);v
}
slasso<-function(d){
 n<-length(d$y);fold<-ceiling(seq_len(n)/(n/10));f<-glmnet::cv.glmnet(d$X,d$y,alpha=1,standardize=TRUE,intercept=TRUE,foldid=fold,type.measure='mse',nlambda=100,parallel=FALSE,thresh=1e-16,maxit=10000000L,keep=TRUE)
 cert<-lasso_kkt(d$X,d$y,f$glmnet.fit);records<-list()
 for(k in 1:10){ix<-which(fold!=k);q<-glmnet::glmnet(d$X[ix,,drop=FALSE],d$y[ix],lambda=f$lambda,alpha=1,standardize=TRUE,intercept=TRUE,thresh=1e-16,maxit=10000000L);cert<-c(cert,lasso_kkt(d$X[ix,,drop=FALSE],d$y[ix],q));records[[k]]<-q}
 be<-as.numeric(coef(f,s='lambda.min'));list(path=matrix(be[-1],n,ncol(d$X),byrow=TRUE),intercepts=rep(be[1],n),breaks=integer(),cv=f,fold_fits=records,kkt=cert,boundary=f$lambda.min%in%range(f$lambda))
}
