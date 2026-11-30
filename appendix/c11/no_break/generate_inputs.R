args<-commandArgs(TRUE);root<-normalizePath(args[1]);setwd(root)
library(jsonlite);library(digest)
dir.create('inputs',showWarnings=FALSE)
protocol<-fromJSON('PROTOCOL.json');stopifnot(protocol$T==600,protocol$pw==10)
manifest<-list();ct<-0L
for(rep in 0:200){
 RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(protocol$seed_base+rep)
 n<-600L;pz<-30L;pw<-10L;kappa<-runif(pz,.4,.6)
 ez<-matrix(rnorm(n*pz,sd=sqrt(2)),n,pz);e<-matrix(rnorm(n*pw,sd=sqrt(2)),n,pw)
 v<-matrix(rnorm(n*pw,sd=sqrt(2)),n,pw);u<-rnorm(n,sd=sqrt(2))
 z0<-rnorm(pz,sd=sqrt(2/(1-kappa^2)));z<-matrix(0,n,pz);z[1,]<-kappa*z0+ez[1,];for(t in 2:n)z[t,]<-kappa*z[t-1,]+ez[t,]
 F<-apply(v,2,cumsum);w<-F+e;X<-cbind(z,w)
 beta1<-c(1,.5,.75,1,rep(0,26),rep(0,8),5/sqrt(n),0)
 beta2<-c(.5,1,1.25,.5,rep(0,26),rep(0,8),10/sqrt(n),0)
 stopifnot(qr(v)$rank==pw,ncol(X)==40,qr(X)$rank==40)
 beta1<-beta1*protocol$scale
 for(design in c('nobreak')){
  truth<-matrix(beta1,n,40,byrow=TRUE);breaks<-integer()
  if(design=='break'){truth[301:600,]<-matrix(beta2,300,40,byrow=TRUE);breaks<-301L}
  d<-list(y=rowSums(X*truth)+u,X=X,truth=truth,breaks=breaks,intercept=rep(0,n),support=which(colSums(abs(truth))>0),seed=protocol$seed_base+rep,
    innovations=list(ez=ez,e=e,v=v,u=u),kappa=kappa,z0=z0,configuration=list(T=n,pz=pz,pw=pw,c1=5,c2=10,design=design,local_coordinate=9,cointegration_rank=0))
  f<-sprintf('inputs/%s_%03d.rds',design,rep);stopifnot(!file.exists(f));wrap<-list(payload=d,sha256=digest(d,algo='sha256'));saveRDS(wrap,f)
  ct<-ct+1L;manifest[[ct]]<-list(design=design,rep=rep,seed=d$seed,path=f,sha=digest(file=f,algo='sha256'),payload_sha=wrap$sha256,data_sha=digest(list(y=d$y,X=d$X,truth=d$truth),algo='sha256'))
 }
}
write_json(list(configuration=protocol,inputs=manifest),'INPUT_MANIFEST.json',pretty=TRUE,auto_unbox=TRUE,digits=17)
cat('GENERATED',ct,'paired design inputs\n')
