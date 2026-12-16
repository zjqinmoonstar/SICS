# New runtime experiment from the UNMODIFIED paper's DGP1, not archived-table recovery.
new_dgp1_data <- function(seed,p) {
  set.seed(seed);n<-400L;jp<-2L
  stopifnot(p %in% c(90L,160L,380L,390L,398L));pz<-pw<-as.integer(p/2);rF<-floor((jp+3)*log(n))+1L
  stopifnot(pz+pw<n,pw-rF>=2L)
  # Independent innovations; the extra u observation implements y_(t+1).
  u<-rnorm(n+1L,sd=sqrt(2));v<-matrix(rnorm(n*rF,sd=sqrt(2)),n,rF)
  e<-matrix(rnorm(n*pw,sd=sqrt(2)),n,pw);ez<-matrix(rnorm(n*pz,sd=sqrt(2)),n,pz)
  F<-apply(v,2,cumsum)
  Qstar<-matrix(0,pw,pw);Qstar[seq(1,7,2),1]<-.5;Qstar[seq(2,8,2),2]<-.5
  for(j in 3:pw) {
    a<-rnorm(pw)
    for(i in seq_len(j-1L))a<-a-sum(a*Qstar[,i])*Qstar[,i]
    Qstar[,j]<-a/sqrt(sum(a*a))
  }
  stopifnot(max(abs(crossprod(Qstar)-diag(pw)))<1e-10)
  Q<-Qstar[,(pw-rF+1L):pw,drop=FALSE]
  w<-F%*%t(Q)+e
  kappa<-runif(pz,.4,.6);z<-matrix(0,n,pz);previous<-rep(0,pz)
  for(t in seq_len(n)){z[t,]<-kappa*previous+ez[t,];previous<-z[t,]}
  active<-floor((1:4)*pz/5)+1L
  breaks<-floor(c(n/3,2*n/3));regime<-1L+(seq_len(n)>breaks[1])+(seq_len(n)>breaks[2])
  beta<-matrix(0,n,pz+pw)
  for(t in seq_len(n)) {
    beta[t,active]<-if(regime[t]==2L)c(.5,1,1,.5)else c(1,-.5,.5,1)
    beta[t,pz+(1:8)]<-if(regime[t]==2L)1.5 else .75
  }
  X<-cbind(z,w);y<-rowSums(X*beta)+u[2:(n+1L)]
  list(X=X,y=y,beta=beta,breaks=breaks,kappa=kappa,Q=Q,
    configuration=list(T=n,pz=pz,pw=pw,p=pz+pw,rF=rF,jp=jp,d=floor(4*log(n))+1L,
      active_stationary=active,active_integrated=pz+(1:8),innovation_variance=2,
      source="Paper Section 4.2 DGP1 equations; pz=pw=p/2 override, rF30 fixed, d24"),seed=seed)
}

