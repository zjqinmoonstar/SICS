base_s<-function(rep){
 stopifnot(rep%in%1:200)
 scenario<-1L;development<-FALSE
 seed<-215030000L+rep
 RNGkind("L'Ecuyer-CMRG",'Inversion','Rejection');set.seed(seed);rng_initial<-.Random.seed
 n<-600L;pz<-36L;p<-pz+12L;burn<-150L
 rz<-.45
 zz<-matrix(rnorm((n+burn)*pz),n+burn,pz)%*%chol(outer(seq_len(pz),seq_len(pz),function(i,j)rz^abs(i-j)))
 z<-zz;for(t in 2:nrow(z))z[t,]<-.3*z[t-1,]+sqrt(.91)*zz[t,]
 z<-z[burn+seq_len(n),,drop=FALSE]
 Q<-matrix(0,12,10);Q[c(1,5,8),1]<-c(1,-1,1)/sqrt(3);Q[cbind(setdiff(1:12,c(1,5,8)),2:10)]<-1
 innovations<-.20*matrix(rnorm(n*10),n,10)%*%chol(outer(1:10,1:10,function(i,j).15^abs(i-j)))
 factors<-apply(innovations,2,cumsum);idiosyncratic<-matrix(rnorm(n*12),n,12)
 X<-cbind(z,factors%*%t(Q)+idiosyncratic)
 base<-numeric(p);base[c(2,7,13,19,pz+1L,pz+5L)]<-c(.8,.7,.6,.5,.65,.65)
 jump<-numeric(p);jump[c(2,13,pz+1L,pz+5L)]<-c(.6,.3,.4,.4)
 levels<-c(0,2,0)
 B<-matrix(rep(base,3L),3L,p,byrow=TRUE)+outer(levels,jump)
 breaks<-c(201L,401L)
 rho<-0
 raw_error<-rnorm(n+burn);noise<-raw_error
 for(t in 2:length(noise))noise[t]<-rho*noise[t-1]+sqrt(1-rho^2)*raw_error[t]
 sigma<-rep(1,n)
 error<-noise[burn+seq_len(n)]*sigma
 regime<-findInterval(seq_len(n),breaks)+1L;truth<-B[regime,,drop=FALSE];y<-rowSums(X*truth)+error
 stopifnot(max(abs(B[,(pz+1L):p,drop=FALSE]%*%Q))<1e-12)
 list(y=y,X=X,truth=truth,coefficients=B,breaks=breaks,support=which(colSums(abs(B))>0),seed=seed,rng_initial=rng_initial,rng_final=.Random.seed,round=3L,scenario=scenario,rep=rep,development=development,dgp_structure=list(Q=Q,pz=pz,factors=factors,idiosyncratic=idiosyncratic,error=error,raw_error=raw_error,rho_u=rho,sigma=sigma,levels=levels,cointegration_rank=2L))
}
design_s<-function(rep){
 dat<-base_s(rep)
 seed<-225029000L+rep
 assign(".Random.seed",dat$rng_initial,envir=.GlobalEnv)
 normal_first<-matrix(rnorm(750L*36L),750L,36L)
 RNGkind("L'Ecuyer-CMRG","Inversion","Rejection");set.seed(seed)
 normal_rest<-matrix(rnorm(750L*24L),750L,24L)
 S<-outer(seq_len(60L),seq_len(60L),function(i,j).45^abs(i-j))
 stopifnot(isTRUE(all.equal(S[36,37],.45)))
 eps<-cbind(normal_first,normal_rest)%*%chol(S)
 zz<-eps
 for(t in 2:750)zz[t,]<-.3*zz[t-1,]+sqrt(.91)*eps[t,]
 w<-dat$X[,37:48,drop=FALSE]
 dat$X<-cbind(zz[151:750,,drop=FALSE],w)
 dat$truth<-cbind(dat$truth[,1:36,drop=FALSE],matrix(0,600,24),dat$truth[,37:48,drop=FALSE])
 dat$coefficients<-cbind(dat$coefficients[,1:36,drop=FALSE],matrix(0,3,24),dat$coefficients[,37:48,drop=FALSE])
 dat$support<-which(colSums(abs(dat$coefficients))>0)
 dat$y<-rowSums(dat$X*dat$truth)+dat$dgp_structure$error
 dat$extension<-list(seed=seed)
 dat$dgp_structure$pz<-60L
 expected<-rbind(c(.8,.7,.6,.5,.65,.65),c(2,.7,1.2,.5,1.45,1.45),c(.8,.7,.6,.5,.65,.65))
 stopifnot(identical(dim(dat$X),c(600L,72L)),identical(dat$support,c(2L,7L,13L,19L,61L,65L)),
   max(abs(dat$coefficients[,dat$support]-expected))<1e-13,
   identical(dat$X[,61:72,drop=FALSE],w),
   max(abs(eps[,1:36]-normal_first%*%chol(S[1:36,1:36])))<1e-12)
 dat
}


design_blocks<-function(rep){
 dat<-base_s(rep)
 seed<-225029000L+rep
 RNGkind("L'Ecuyer-CMRG",'Inversion','Rejection');set.seed(seed);initial<-.Random.seed
 innovations<-matrix(rnorm(750L*24L),750L,24L)%*%chol(outer(1:24,1:24,function(i,j).45^abs(i-j)))
 added<-innovations;for(t in 2:750)added[t,]<-.3*added[t-1,]+sqrt(.91)*innovations[t,]
 dat$X<-cbind(dat$X,added[151:750,,drop=FALSE]);dat$truth<-cbind(dat$truth,matrix(0,600,24));dat$coefficients<-cbind(dat$coefficients,matrix(0,3,24))
 dat$extension<-list(p=72L,base_p=48L,seed=seed,rng_initial=initial,rng_final=.Random.seed,added_indices=49:72)
 dat
}
