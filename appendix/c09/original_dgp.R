# No function in this file has been numerically executed during preparation.
m13_ar <- function(initial,innovation,rho) {
  out<-innovation
  previous<-initial
  for(t in seq_len(nrow(innovation))) {
    previous<-rho*previous+sqrt(1-rho^2)*innovation[t,]
    out[t,]<-previous
  }
  out
}

m13_generate <- function(k,scenario,m,r,cfg=m13_config()) {
  stopifnot(k %in% seq_along(cfg$T),scenario %in% cfg$scenarios,m %in% cfg$m,
            r %in% seq_len(cfg$replications))
  T<-cfg$T[k];p<-cfg$pz+cfg$pw;seed<-m13_seed(k,r,cfg)
  do.call(RNGkind,as.list(cfg$rng));set.seed(seed)
  rng_before<-.Random.seed
  # Identical draw order for ALL scenarios and m; never draw conditionally.
  z0<-rnorm(cfg$pz);xi<-matrix(rnorm(T*cfg$pz),T,cfg$pz)
  e0<-rnorm(cfg$pw);eta<-matrix(rnorm(T*cfg$pw),T,cfg$pw)
  v<-matrix(rnorm(T*cfg$rF),T,cfg$rF);eps<-rnorm(T)
  contamination_uniform<-runif(T);sign_uniform<-runif(T)
  z<-m13_ar(z0,xi,cfg$rho_z);e<-m13_ar(e0,eta,cfg$rho_e)
  F<-apply(v,2,cumsum);Q<-matrix(0,cfg$pw,cfg$rF)
  for(j in seq_len(cfg$rF)) Q[seq.int(5L*(j-1L)+1L,5L*j),j]<-1/sqrt(5)
  w<-F%*%t(Q)+e
  cdate<-floor(cfg$nuisance_fraction*T)+1L
  episode<-seq.int(floor(cfg$episode_fraction[1]*T)+1L,floor(cfg$episode_fraction[2]*T))
  B<-contamination_uniform<cfg$outlier_probability
  signs<-ifelse(sign_uniform<.5,-1,1)
  u<-eps;q<-numeric(T);nuisance<-integer();sd_path<-rep(1,T)
  if(scenario=='variance_break') {
    sd_path[seq.int(cdate,T)]<-cfg$variance_sd;nuisance<-cdate
  }
  if(scenario=='conditional_het') sd_path<-sqrt(cfg$het_base+cfg$het_weight*z[,10]^2)
  if(scenario=='volatility_episode') {
    sd_path[episode]<-cfg$episode_sd;nuisance<-c(min(episode),max(episode)+1L)
  }
  u<-eps*sd_path
  if(scenario=='outliers') {u<-u+cfg$outlier_magnitude*B*signs;nuisance<-which(B)}
  if(scenario=='distribution_change') {z[seq.int(cdate,T),]<-cfg$predictor_scale*z[seq.int(cdate,T),];nuisance<-cdate}
  if(scenario=='misspecified') q<-cfg$nonlinear*(z[,5]^2-1)
  X<-cbind(z,w)
  breaks<-if(m==0L)integer()else if(m==1L)as.integer(floor(T/2)+1L)else as.integer(c(floor(T/3)+1L,floor(2*T/3)+1L))
  regime<-findInterval(seq_len(T),breaks)+1L
  gamma<-matrix(0,T,p);gamma[,cfg$active]<-matrix(rep(cfg$A,each=T),T,length(cfg$active))
  if(m%in%c(1L,2L)) gamma[regime==2L,cfg$active]<-matrix(rep(cfg$B,each=sum(regime==2L)),sum(regime==2L),length(cfg$active))
  mu_linear<-rowSums(X*gamma);mu<-mu_linear+q;y<-mu+u
  list(study_id=cfg$study_id,seed=seed,size_index=k,replicate=r,scenario=scenario,
       T=T,m=m,X=X,y=y,truth=gamma,support=cfg$active,breaks=breaks,
       intercept_truth=numeric(T),q=q,u=u,mu=mu,mu_linear=mu_linear,
       nuisance=as.integer(nuisance),sd_path=sd_path,Q=Q,
       primitives=list(z0=z0,xi=xi,e0=e0,eta=eta,v=v,eps=eps,
         contamination_uniform=contamination_uniform,sign_uniform=sign_uniform),
       rng=list(kind=RNGkind(),before=rng_before,after=.Random.seed))
}
