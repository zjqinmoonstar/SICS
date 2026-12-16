# Source: archived frozen generator 2026-11-06; formal later Case A/B/AB only (200 each).
args<-commandArgs(TRUE);base<-args[1];stopifnot(length(args) %in% c(1L,2L)); maxrep<-if(length(args)==2L) as.integer(args[2]) else 200L;stopifnot(maxrep %in% 1:200);library(jsonlite);library(digest)
dir.create(file.path(base,'inputs'),showWarnings=FALSE)
RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
gen<-function(st,rep,development){
 assign('.Random.seed',st,envir=.GlobalEnv);n<-400L
 ar<-function(p){init<-rnorm(p);innov<-matrix(rnorm(n*p,sd=sqrt(.91)),n,p);v<-matrix(0,n,p);v[1,]<-.3*init+innov[1,];for(i in 2:n)v[i,]<-.3*v[i-1,]+innov[i,];list(value=v,initial=init,innov=innov)}
 z<-ar(20);e<-ar(20);vi<-matrix(rnorm(n*5),n,5);F<-apply(vi,2,cumsum);u<-ar(1);Q<-matrix(0,20,5);for(k in 1:5)Q[(4*k-3):(4*k),k]<-.5
 X<-cbind(z$value,F%*%t(Q)+e$value);truth<-matrix(0,n,40);truth[,c(1,2,21,22)]<-matrix(c(1,.5,.5,-.5),n,4,byrow=TRUE)
 stopifnot(max(abs(crossprod(Q)-diag(5)))<1e-14,max(abs(Q%*%rep(0,5)))==0,max(abs(crossprod(Q,truth[1,21:40])))<1e-14)
 lapply(c('A','B','AB'),function(design){
  beta<-truth;a<-numeric(n);if(design%in%c('B','AB'))beta[201:n,1]<-2;if(design%in%c('A','AB'))a[201:n]<-1
  y<-a+rowSums(X*beta)+as.numeric(u$value);br<-if(design%in%c('B','AB'))201L else integer();allbr<-if(design=='N')integer() else 201L
  dat<-list(y=y,X=X,truth=beta,intercept=a,breaks=br,all_breaks=allbr,support=c(1L,2L,21L,22L),rep=rep,design=design,T=n,pz=20L,pw=20L,rF=5L,rng_state=st,development=development,Q=Q,innovations=list(z=z,e=e,f=vi,u=u))
  stopifnot(max(abs(y-a-rowSums(X*beta)-as.numeric(u$value)))<1e-12)
  file<-sprintf('%s%s_%03d.rds',if(development)'dev_' else '',design,rep);path<-file.path(base,'inputs',file);stopifnot(!file.exists(path));saveRDS(list(payload=dat,sha256=digest(dat,algo='sha256')),path)
  list(input=paste0('inputs/',file),file_sha=digest(file=path,algo='sha256'),payload_sha=digest(dat,algo='sha256'),rng_state=st,rep=rep,design=design,development=development)
 })
}
set.seed(19091030);s<-.Random.seed;rows<-list();for(i in seq_len(maxrep)){rows<-c(rows,gen(s,i,FALSE));s<-parallel::nextRNGStream(s)}
write_json(rows,file.path(base,'INPUT_MANIFEST.json'),auto_unbox=TRUE,pretty=TRUE,digits=17)


