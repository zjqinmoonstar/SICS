design_v<-function(rep){
 stopifnot(rep%in%1:200)
 scenario<-1L;development<-FALSE
 seed<-215030000L+rep
 RNGkind("L'Ecuyer-CMRG",'Inversion','Rejection');set.seed(seed);rng_initial<-.Random.seed
 n<-600L;pz<-24L;p<-pz+12L;burn<-150L
 rz<-.25
 zz<-matrix(rnorm((n+burn)*pz),n+burn,pz)%*%chol(outer(seq_len(pz),seq_len(pz),function(i,j)rz^abs(i-j)))
 z<-zz;for(t in 2:nrow(z))z[t,]<-.3*z[t-1,]+sqrt(.91)*zz[t,]
 z<-z[burn+seq_len(n),,drop=FALSE]
 Q<-matrix(0,12,10);Q[c(1,5,8),1]<-c(1,-1,1)/sqrt(3);Q[cbind(setdiff(1:12,c(1,5,8)),2:10)]<-1
 innovations<-.20*matrix(rnorm(n*10),n,10)%*%chol(outer(1:10,1:10,function(i,j).15^abs(i-j)))
 factors<-apply(innovations,2,cumsum);idiosyncratic<-matrix(rnorm(n*12),n,12)
 X<-cbind(z,factors%*%t(Q)+idiosyncratic)
 B<-matrix(0,3L,p);B[c(1L,3L),2L]<-1.2;B[2L,c(25L,29L)]<-1
 levels<-c(0,1,0);breaks<-c(201L,401L)
 rho<-0
 raw_error<-rnorm(n+burn);noise<-raw_error
 for(t in 2:length(noise))noise[t]<-rho*noise[t-1]+sqrt(1-rho^2)*raw_error[t]
 sigma<-rep(1,n)
 error<-noise[burn+seq_len(n)]*sigma
 regime<-findInterval(seq_len(n),breaks)+1L;truth<-B[regime,,drop=FALSE];y<-rowSums(X*truth)+error
 stopifnot(max(abs(B[,(pz+1L):p,drop=FALSE]%*%Q))<1e-12)
 list(y=y,X=X,truth=truth,coefficients=B,breaks=breaks,support=which(colSums(abs(B))>0),seed=seed,rng_initial=rng_initial,rng_final=.Random.seed,round=3L,scenario=scenario,rep=rep,development=development,dgp_structure=list(Q=Q,pz=pz,factors=factors,idiosyncratic=idiosyncratic,error=error,raw_error=raw_error,rho_u=rho,sigma=sigma,levels=levels,cointegration_rank=2L))
}
argv<-commandArgs(TRUE)
stopifnot(length(argv)%in%4:5)
root<-normalizePath(argv[1]);arm<-argv[2];k<-as.integer(argv[3]);dest<-argv[4]
stopifnot(arm%in%c('sics','all','oracle','V'),k%in%1:200,!file.exists(dest))
source(file.path(root,'ratio','design_s.R'))
design<-if(length(argv)==5L)argv[5] else 'blocks'
stopifnot(design%in%c('blocks','paper'),arm!='V'||length(argv)==4L)
if(arm=='V'){
 dat<-design_v(k)
}else dat<-if(design=='paper')design_s(k) else design_blocks(k)
eng<-file.path(root,if(arm%in%c('all','sics'))'no_sics' else 'baseline')
source(file.path(root,'adapter_engine.R'))
setting<-list(screen=if(arm=='V')'sics' else arm)
e<-load_engine(eng,setting,dat)
a<-e$fit_A(dat[c('y','X')])
score<-function(f){
 b<-sort(as.integer(f$breaks));ix<-c(1L,b,601L)
 d<-abs(outer(b,dat$breaks,'-'))
 hd<-if(length(b))max(apply(d,1,min),apply(d,2,min))/6 else NA_real_
 path<-matrix(0,600,ncol(dat$X))
 for(i in seq_along(f$regimes)){r<-f$regimes[[i]];j<-ix[i]:(ix[i+1L]-1L);if(length(r$selected))path[j,r$selected]<-matrix(r$fit$beta,length(j),length(r$selected),byrow=TRUE)}
 list(PCE=length(b)==2L,HD100=hd,full_MSE=mean(rowSums((path-dat$truth)^2)))
}
ans<-list(arm=arm,design=if(arm=="V")"V" else design,rep=k,with_ic2=score(a$fit))
if(arm=='V')ans$without_ic2<-score(derive_no_ic2(e,dat,a))
jsonlite::write_json(ans,dest,auto_unbox=TRUE,na='null',digits=17)
