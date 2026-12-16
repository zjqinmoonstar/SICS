draw<-function(seed,scale,coordinate=9L){
 stopifnot(coordinate%in%c(9L,10L))
 RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(seed)
 n<-600L;pz<-30L;pw<-10L;kappa<-runif(pz,.4,.6)
 ez<-matrix(rnorm(n*pz,sd=sqrt(2)),n,pz);e<-matrix(rnorm(n*pw,sd=sqrt(2)),n,pw)
 v<-matrix(rnorm(n*pw,sd=sqrt(2)),n,pw);u<-rnorm(n,sd=sqrt(2))
 z0<-rnorm(pz,sd=sqrt(2/(1-kappa^2)));z<-matrix(0,n,pz);z[1,]<-kappa*z0+ez[1,];for(t in 2:n)z[t,]<-kappa*z[t-1,]+ez[t,]
 F<-apply(v,2,cumsum);w<-F+e;X<-cbind(z,w)
 beta1<-c(1,.5,.75,1,rep(0,36))
 beta1[30L+coordinate]<-5/sqrt(n)
 truth<-matrix(scale*beta1,n,40,byrow=TRUE)
 list(X=X,y=rowSums(X*truth)+u,truth=truth,breaks=integer(),intercept=numeric(n),support=which(colSums(abs(truth))>0))
}
