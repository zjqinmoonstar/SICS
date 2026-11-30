args<-commandArgs(TRUE);root<-normalizePath(args[1]);setwd(root);library(jsonlite);library(digest)
p<-fromJSON('PROTOCOL.json');manifest<-list();basechecks<-list();n<-p$T;b<-floor(n/2)+1L;pz<-p$pz;pw<-p$pw
stopifnot(pz>=5,pw>=3,n==600)
reps<-seq.int(p$rep_start,p$rep_end); stopifnot(length(reps)==50L,p$reps==50L,min(reps)==151L,max(reps)==200L); for(rep in reps){
 s<-p$seed_base+rep;set.seed(s);kappa<-runif(5,.4,.6);z0<-rnorm(5,sd=sqrt(2/(1-kappa^2)))
 ez<-matrix(rnorm(n*5,sd=sqrt(2)),n,5);z<-matrix(0,n,5);last<-z0
 for(t in seq_len(n)){z[t,]<-kappa*last+ez[t,];last<-z[t,]}
 v<-matrix(rnorm(n*3,sd=sqrt(2)),n,3);e<-matrix(rnorm(n*3,sd=sqrt(2)),n,3);w<-apply(v,2,cumsum)+e
 baseX<-cbind(z,w)
 set.seed(s+100000L)
 if(pz>5)for(j in seq_len(pz-5)){
  kj<-runif(1,.4,.6);zj0<-rnorm(1,sd=sqrt(2/(1-kj^2)));ezj<-rnorm(n,sd=sqrt(2));zj<-numeric(n);last<-zj0
  for(t in seq_len(n)){zj[t]<-kj*last+ezj[t];last<-zj[t]}
  kappa<-c(kappa,kj);z0<-c(z0,zj0);ez<-cbind(ez,ezj);z<-cbind(z,zj)
 }
 set.seed(s+200000L)
 if(pw>3)for(j in seq_len(pw-3)){
  vj<-rnorm(n,sd=sqrt(2));ej<-rnorm(n,sd=sqrt(2));v<-cbind(v,vj);e<-cbind(e,ej);w<-cbind(w,cumsum(vj)+ej)
 }
 set.seed(s+300000L);ar_e<-rnorm(n,sd=sqrt(2));u0<-rnorm(1,sd=sqrt(2));u<-numeric(n);last<-u0
 for(t in seq_len(n)){u[t]<-p$rho*last+sqrt(1-p$rho^2)*ar_e[t];last<-u[t]}
 B<-matrix(0,n,pz+pw);B[1:(b-1),1:5]<-matrix(p$zscale*c(1,.5,.75,1,0),b-1,5,byrow=TRUE);B[b:n,1:5]<-matrix(p$zscale*c(.5,1,1.25,.5,0),n-b+1,5,byrow=TRUE);B[,pz+3]<-c(rep(p$wcoef[1],b-1),rep(p$wcoef[2],n-b+1));X<-unname(cbind(z,w));y<-rowSums(X*B)+u
 d<-list(y=y,X=X,truth=B,breaks=as.integer(b),intercept=rep(0,n),support=c(1L,2L,3L,4L,as.integer(pz+3)),seed=s,innovations=list(ez=ez,e=e,v=v,u=u,ar_innovation=ar_e,ar_initial=u0),kappa=kappa,z0=z0,configuration=p,provenance=list(RNG='four independent named Mersenne-Twister streams with nested extras',seed_offsets=c(base=0,zextra=100000,wextra=200000,u=300000),w_definition='cumsum(v)+e; independent N(0,2) v and e',base_X_sha256=digest(unname(baseX),algo='sha256'),u_sha256=digest(u,algo='sha256'),y_sha256=digest(y,algo='sha256')))
 stopifnot(qr(X)$rank==pz+pw,qr(v)$rank==pw,identical(unname(baseX),X[,c(1:5,pz+1:3)]),all(is.finite(y)),max(abs(y-rowSums(X*B)-u))<1e-11)
 f<-sprintf('inputs/break_%03d.rds',rep);q<-list(payload=d,sha256=digest(d,algo='sha256'));saveRDS(q,f);manifest[[length(manifest)+1L]]<-list(design='break',rep=rep,seed=s,path=f,sha=digest(file=f,algo='sha256'),payload_sha=q$sha256)
 basechecks[[length(basechecks)+1L]]<-list(rep=rep,base_X_sha256=d$provenance$base_X_sha256,u_sha256=d$provenance$u_sha256,y_sha256=d$provenance$y_sha256)
}
write_json(list(configuration=p,inputs=manifest),'INPUT_MANIFEST.json',pretty=TRUE,auto_unbox=TRUE,digits=17)
write_json(basechecks,'BASE_PAIRING_SHA256.json',pretty=TRUE,auto_unbox=TRUE)
write_json(list(ok=TRUE,n=length(reps),rep_start=min(reps),rep_end=max(reps),T=n,pz=pz,pw=pw,cointegration_rank=0,fixed_I1_coefficients=p$wcoef,AR_error_rho=p$rho,stationary_error_variance=2,seed_base=p$seed_base,all_methods_identical_input=TRUE),'DGP_CHECK.json',pretty=TRUE,auto_unbox=TRUE)
