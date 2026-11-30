# Definitions only; sourcing this module does not generate data.
m14_cases <- function() data.frame(
 id=c('A_T1200','B_T600','B_T2400','C_weak_T1200'),
 T=c(1200L,600L,2400L,1200L),jump_scale=c(1,1,1,.6),
 case_index=1:4,replications=200L)
m14_seed <- function(case_index,replicate) {
 stopifnot(case_index%in%1:4,replicate%in%1:200)
 as.integer(1410240000+10000*case_index+replicate)
}
m14_generate <- function(T,jump_scale,seed) {
 RNGkind('L\'Ecuyer-CMRG','Inversion','Rejection');set.seed(seed)
 # z has stationary covariance Sigma, AR coefficient .25; no burn-in needed.
 pz<-24L;pw<-24L;rF<-4L;rho<-.25
 Sigma<-outer(1:pz,1:pz,function(i,j).25^abs(i-j));C<-chol(Sigma)
 Z<-matrix(0,T,pz);Z[1,]<-drop(rnorm(pz)%*%C)
 if(T>1L)for(t in 2:T)Z[t,]<-rho*Z[t-1,]+sqrt(1-rho^2)*drop(rnorm(pz)%*%C)
 E<-matrix(rnorm(T*pw),T,pw)
 F<-apply(matrix(rnorm(T*rF),T,rF),2,cumsum)
 Lambda<-matrix(0,pw,rF)
 for(j in 1:rF)Lambda[((j-1L)*6L+1L):(j*6L),j]<-1/sqrt(6)
 W<-F%*%t(Lambda)+E;X<-cbind(Z,W)
 u<-numeric(T);u[1]<-rnorm(1)
 if(T>1L)for(t in 2:T)u[t]<-.2*u[t-1]+sqrt(1-.2^2)*rnorm(1)
 # Rows contain z[2,7,13,20], then the two cointegrating contrast amplitudes.
 B<-rbind(c(.7,.8,.6,.7,.55,.50),c(1.1,.5,.9,.4,.85,.75),
          c(.65,.85,.55,.8,.50,.45))
 B<-sweep(jump_scale*sweep(B,2,B[1,],'-'),2,B[1,],'+')
 G<-matrix(0,3,pz+pw);G[,c(2,7,13,20)]<-B[,1:4]
 G[,25]<-B[,5];G[,26]<- -B[,5];G[,31]<-B[,6];G[,32]<- -B[,6]
 breaks<-as.integer(floor(c(.317,.691)*T)+1L)
 truth<-G[findInterval(seq_len(T),breaks)+1L,,drop=FALSE]
 y<-rowSums(X*truth)+u
 list(y=y,X=X,truth=truth,breaks=breaks,support=c(2L,7L,13L,20L,25L,26L,31L,32L),
      seed=seed,T=T,jump_scale=jump_scale,Lambda=Lambda,regime_coefficients=G)
}
