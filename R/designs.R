sics_assert <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}

sics_config <- function(id = "baseline", T = 400L, pz = 20L, pw = 20L,
                         rF = 6L, breaks = NULL, y_scale=1) {
  if (is.null(breaks)) breaks <- floor(c(1/3, 2/3) * T) + 1L
  configuration <- list(id=id, T=as.integer(T), pz=as.integer(pz), pw=as.integer(pw),
    rF=as.integer(rF), breaks=as.integer(breaks), y_scale=y_scale)
  configuration
}

sics_gaussian_correlated <- function(T, p, rho = 0) {
  covariance <- rho^abs(outer(seq_len(p),seq_len(p),"-"))
  matrix(rnorm(T*p),T,p) %*% chol(covariance)
}

sics_generate <- function(configuration,odd=.5,rho=0) {
  cfg <- configuration
  T <- cfg$T; pz <- cfg$pz; pw <- cfg$pw; p <- pz+pw; rF <- cfg$rF
  sics_assert(pz >= 8 && pw >= 8 && rF > 0 && rF <= pw-2, "Invalid DGP dimensions")
  points <- c(1L, sort(cfg$breaks), T+1L)
  sics_assert(all(diff(points)>1), "Regime size")

  ez <- sqrt(2)*sics_gaussian_correlated(T,pz,rho)
  e <- sqrt(2)*sics_gaussian_correlated(T,pw,rho)
  v <- sqrt(2)*matrix(rnorm(T*rF),T,rF)
  u <- sqrt(2)*rnorm(T)
  kappa <- runif(pz,.4,.6)
  z <- matrix(0,T,pz); previous <- rep(0,pz)
  for (t in seq_len(T)) { previous <- kappa*previous+ez[t,]; z[t,] <- previous }
  q1 <- q2 <- numeric(pw); q1[c(1,3,5,7)] <- .5; q2[c(2,4,6,8)] <- .5
  orthogonal <- qr.Q(qr(cbind(q1,q2,matrix(rnorm(pw*(pw-2)),pw,pw-2))))
  Q <- orthogonal[,seq.int(pw-rF+1,pw),drop=FALSE]
  factors <- apply(v,2,cumsum)
  if (rF==1) factors <- matrix(factors,T,1)
  w <- factors %*% t(Q)+e
  X <- cbind(z,w)
  active_z <- floor(seq_len(4)*pz/5)+1L
  beta <- matrix(0,p,length(points)-1L)
  b_odd <- c(1,odd,.5,1); b_even <- c(.5,1,1,.5)
  for (regime in seq_len(ncol(beta))) {
    even <- regime %% 2 == 0
    beta[active_z,regime] <- b_odd + as.numeric(even)*(b_even-b_odd)
    coint_amp <- .75+as.numeric(even)*.75
    beta[pz+seq_len(8),regime] <- coint_amp
  }
  true_path <- matrix(0,T,p); signal <- numeric(T)
  for (regime in seq_len(ncol(beta))) {
    at <- seq.int(points[regime],points[regime+1]-1L)
    true_path[at,] <- matrix(beta[,regime],length(at),p,byrow=TRUE)
    signal[at] <- drop(X[at,,drop=FALSE] %*% beta[,regime])
  }
  mean_path <- numeric(T)
  y <- cfg$y_scale*(signal+u+mean_path)
  true_path <- cfg$y_scale*true_path
  sics_assert(max(abs(crossprod(Q,beta[pz+seq_len(pw),,drop=FALSE]))) < 1e-7,
               "DGP failed cointegration constraint")
  list(y=y,X=X,truth=true_path,breaks=cfg$breaks,noise=u,
       support=which(colSums(abs(true_path))>0),Q=Q,
       intercept=cfg$y_scale*mean_path,configuration=cfg)
}

scheme_A_table1_config <- function(job) {
  T <- as.integer(job$T); pz <- as.integer(floor((job$jp+1)*T^.45)+1L)
  rf <- as.integer(floor((job$jp+3)*log(T))+1L); K <- job$dgp+2L
  sics_config(T=T,pz=pz,pw=pz,rF=rf,breaks=as.integer(floor(T*(1:(K-1))/K)))
}

table2_design <- function(configuration) {
  stopifnot(configuration %in% 1:30)
  i <- configuration - 1L
  T <- c(400L, 500L, 600L)[i %/% 10L + 1L]
  jp <- c(.3, .4, .5, .6, .7)[(i %% 10L) %/% 2L + 1L]
  m0 <- i %% 2L + 2L
  list(T=T,jp=jp,m0=m0)
}
table2_data <- function(job) {
  T <- job$T
  pz <- floor((job$jp + 1) * T^.45) + 1L
  pw <- max(8L,floor(job$jp*T^.45),floor(5*log(T))+1L-pz)
  m<-job$m0
  config<-sics_config(    T = T, pz = pz, pw = pw, rF = floor(log(T)),
    breaks = floor(seq_len(m) * T / (m + 1L)) + 1L)
  sics_generate(config)
}

design44 <- function(cfg) {
  stopifnot(cfg %in% 31:57)
  j <- cfg - 31L
  list(T = c(400L, 500L, 600L)[j %/% 9L + 1L],
       jp = (j %% 9L) %/% 3L + 2L,
       b0 = c(0.2, 0.3, 0.4)[j %% 3L + 1L])
}
data_study <- function(cfg) {
  row <- design44(cfg)
  T <- row$T
  jp <- row$jp
  pz <- floor((jp + 1) * T^.45) + 1L
  rF <- floor((jp + 3) * log(T)) + 1L
  conf <- sics_config(id = paste0("section4.4_cfg", cfg),
                       T = T, pz = pz, pw = pz, rF = rF, breaks = integer())
  dat <- sics_generate(conf)
  noise <- dat$y - rowSums(dat$X * dat$truth)
  beta <- numeric(2L * pz)
  beta[pz + seq_len(8)] <- .75 * row$b0
  dat$truth <- matrix(beta, T, length(beta), byrow = TRUE)
  dat$y <- drop(dat$X %*% beta) + noise
  dat$support <- pz + seq_len(8)
  dat
}

foldid_vec <- function(TT, k) {
  stopifnot(TT >= k, k >= 1L)
  ceiling(seq_len(TT) / (TT / k))
}

c06_generate <- function(rho) {
  stopifnot(
            length(rho)==1L, rho %in% c(0,.3,.6,.9))
  T <- 600L; pz <- 20L; pw <- 20L; rF <- 6L
  breaks <- c(201L,401L)
  correlated <- function(p) {
    covariance <- .50^abs(outer(seq_len(p),seq_len(p),"-"))
    matrix(rnorm(T*p),T,p) %*% chol(covariance)
  }
  ez <- sqrt(2)*correlated(pz)
  e <- sqrt(2)*correlated(pw)
  v <- sqrt(2)*matrix(rnorm(T*rF),T,rF)
  epsilon <- sqrt(2)*rnorm(T)
  kappa <- runif(pz,.4,.6)
  z <- matrix(0,T,pz); previous <- numeric(pz)
  for (t in seq_len(T)) {
    previous <- kappa*previous+ez[t,]
    z[t,] <- previous
  }
  q1 <- q2 <- numeric(pw)
  q1[c(1,3,5,7)] <- .5; q2[c(2,4,6,8)] <- .5
  basis <- qr.Q(qr(cbind(q1,q2,matrix(rnorm(pw*(pw-2L)),pw,pw-2L))))
  Q <- basis[,seq.int(pw-rF+1L,pw),drop=FALSE]
  X <- cbind(z,apply(v,2,cumsum)%*%t(Q)+e)
  active_z <- c(5L,9L,13L,17L)
  beta <- matrix(0,pz+pw,3L)
  beta[active_z,] <- cbind(c(1,.5,.5,1),c(.5,1,1,.5),c(1,.5,.5,1))
  beta[pz+seq_len(8),] <- matrix(c(.75,1.5,.75),8L,3L,byrow=TRUE)
  truth <- matrix(0,T,pz+pw); signal <- numeric(T)
  starts <- c(1L,breaks); ends <- c(breaks-1L,T)
  for (regime in seq_along(starts)) {
    ii <- seq.int(starts[regime],ends[regime])
    truth[ii,] <- matrix(beta[,regime],length(ii),pz+pw,byrow=TRUE)
    signal[ii] <- drop(X[ii,,drop=FALSE]%*%truth[ii[1],])
  }
  u <- rho*v[,1]+sqrt(1-rho^2)*epsilon
  list(y=signal+u,X=X,truth=truth,breaks=breaks,
       support=which(colSums(abs(truth))>0),Q=Q,intercept=numeric(T))
}
m14_generate <- function(T,jump_scale=1.25) {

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

 B<-rbind(c(.7,.8,.6,.7,.55,.50),c(1.1,.5,.9,.4,.85,.75),
          c(.65,.85,.55,.8,.50,.45))
 B<-sweep(jump_scale*sweep(B,2,B[1,],'-'),2,B[1,],'+')
 G<-matrix(0,3,pz+pw);G[,c(2,7,13,20)]<-B[,1:4]
 G[,25]<-B[,5];G[,26]<- -B[,5];G[,31]<-B[,6];G[,32]<- -B[,6]
 breaks<-as.integer(ceiling(c((32*T+1)/100,(7*T+1)/10)))
 truth<-G[findInterval(seq_len(T),breaks)+1L,,drop=FALSE]
 y<-rowSums(X*truth)+u
 list(y=y,X=X,truth=truth,breaks=breaks,support=c(2L,7L,13L,20L,25L,26L,31L,32L),
      T=T,jump_scale=jump_scale,Lambda=Lambda,regime_coefficients=G)
}
m13_config <- function() list(
  T=600L, pz=40L, pw=20L, rF=4L,

  scenarios=c('baseline','variance_break','conditional_het','outliers',
              'volatility_episode','distribution_change','misspecified'),
  m=1L,
  active=c(5L,15L,25L,35L,41L,42L),
  A=c(.845,.5475,.5475,.845,.705,-.705), B=c(.455,1.0025,1.0025,.455,1.095,-1.095),
  rho_z=.3, rho_e=.2, variance_sd=1.20, het_base=.84, het_weight=.16,
  outlier_probability=.005, outlier_magnitude=2.4, episode_sd=1.28,
  episode_fraction=c(.70,.80), predictor_scale=1.16, nonlinear=.12, nuisance_fraction=1/3)

m13_ar <- function(initial,innovation,rho) {
  out<-innovation
  previous<-initial
  for(t in seq_len(nrow(innovation))) {
    previous<-rho*previous+sqrt(1-rho^2)*innovation[t,]
    out[t,]<-previous
  }
  out
}

m13_generate <- function(scenario,cfg=m13_config()) {
  T<-cfg$T;p<-cfg$pz+cfg$pw;m<-1L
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
  list(X=X,y=y,truth=gamma,support=cfg$active,breaks=breaks)
}
generate16<-function(config) {
 n<-as.integer(config$T);stopifnot(n==600L)
 pz<-20L;pw<-20L;p<-pz+pw;burn<-0L;N<-n
 scenario<-config$scenario
 rho<-config$rho;crossrho<-config$crossrho
 ez0<-matrix(rnorm(N*pz),N,pz);ew0<-matrix(rnorm(N*pw),N,pw)
 vf<-matrix(rnorm(N*10L),N,10L);u0<-rnorm(N);taildf<-if(is.null(config$tail_df))5 else config$tail_df;tail0<-rt(N,df=taildf)

 sigz<-outer(seq_len(pz),seq_len(pz),function(a,b)crossrho^abs(a-b))
 sigw<-outer(seq_len(pw),seq_len(pw),function(a,b)crossrho^abs(a-b))
 scale_w<-if(scenario=='correlated')seq(.7,1.3,length.out=pw)else rep(1,pw)
 if(!is.null(config$innovation_scale))scale_w<-seq(config$innovation_scale[[1]],config$innovation_scale[[2]],length.out=pw)
 ez<-ez0%*%chol(sigz)*sqrt(1-rho^2)
 ew<-sweep(ew0%*%chol(sigw),2,scale_w,'*')
 Z<-matrix(0,N,pz);Z[1,]<-ez[1,]/sqrt(1-rho^2)
 for(t in 2:N)Z[t,]<-rho*Z[t-1L,]+ez[t,]
 F<-apply(vf,2,cumsum)
 Q<-matrix(0,pw,10L);for(j in 1:10)Q[c(2*j-1L,2*j),j]<-1/sqrt(2)
 if(scenario=='dense_cointegration') {
  Q<-readRDS('appendix/c10/Q_dense.rds')
 }
 W<-F%*%t(Q)+ew
 ids<-burn+seq_len(n);X<-cbind(Z[ids,,drop=FALSE],W[ids,,drop=FALSE])
 basefrac<-c(.20,.70)
 breaks<-as.integer(floor(n*basefrac)+1L)
 if(scenario=='no_break')breaks<-integer()
 if(scenario%in%c('sign_control'))breaks<-as.integer(n/2+1L)
 if(scenario=='sign_unbalanced')breaks<-as.integer(.30*n+1L)
 if(scenario=='irregular')breaks<-as.integer(floor(n*c(.18,.49,.79))+1L)
 if(scenario=='close'){gap<-if(is.null(config$close_gap))40 else config$close_gap;breaks<-as.integer(c(.45*n,.45*n+gap)+1L)}
 if(scenario%in%c('growing'))breaks<-as.integer(floor(seq_len(config$m)*n/(config$m+1L))+1L)
 A<-B<-numeric(p)

 A[pz+1:4]<-c(.55,-.55,.40,-.40)
 A[c(1,4,7)]<-c(.60,.75,-.45);B[c(1,4,7)]<-c(1.15,.25,-1.05);B[pz+1:4]<-c(1.05,-1.05,.80,-.80)
 if(scenario=='entry_exit'){B[4]<-0;B[10]<-.75}
 if(scenario%in%c('sign_unbalanced')){A[1]<-.8;B[1]<--.8}
 if(scenario=='sign_control'){A[1]<-.8;B[1]<-.8}
 if(scenario=='weak_coefficients'){v<-if(is.null(config$weak_scale)) .45 else config$weak_scale;A<-A*v;B<-B*v}
 if(scenario=='weak_breaks'){v<-if(is.null(config$jump_scale)) .25 else config$jump_scale;B<-A+v*(B-A)}

 if(!is.null(config$coefficient_multiplier)){A<-A*config$coefficient_multiplier;B<-B*config$coefficient_multiplier}

 stopifnot(max(abs(t(Q)%*%A[pz+seq_len(pw)]))<1e-10,max(abs(t(Q)%*%B[pz+seq_len(pw)]))<1e-10)
 stopifnot(all(A[pz+5:20]==0),all(B[pz+5:20]==0),abs(sum(A[pz+seq_len(pw)]))<1e-10,abs(sum(B[pz+seq_len(pw)]))<1e-10)
 seg<-findInterval(seq_len(n),breaks)+1L
 truth<-t(vapply(seg,function(s)if(s%%2L==1L)A else B,numeric(p)))
 u<-u0[ids]
 if(scenario=='heavy_tail')u<-tail0[ids]*sqrt((taildf-2)/taildf)
 if(scenario=='heteroskedastic'){v<-config$hetero_weight;u<-u*sqrt(1-v+v*Z[ids,2]^2)}

 y<-rowSums(X*truth)+u
 stopifnot(N<=800L,nrow(X)==n,length(y)==n)
 list(X=X,y=y,truth=truth,breaks=breaks,support=which(colSums(truth!=0)>0),
      Q=Q)
}
draw<-function(scale,coordinate=10L){
 stopifnot(coordinate==10L)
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
design18<-function(){
 p<-list(zscale=2,wcoef=c(.25,.5),rho=.8);n<-600L;b<-301L;pz<-20L;pw<-12L
 kappa<-runif(5,.4,.6);z0<-rnorm(5,sd=sqrt(2/(1-kappa^2)))
 ez<-matrix(rnorm(n*5,sd=sqrt(2)),n,5);z<-matrix(0,n,5);last<-z0
 for(t in seq_len(n)){z[t,]<-kappa*last+ez[t,];last<-z[t,]}
 v<-matrix(rnorm(n*3,sd=sqrt(2)),n,3);e<-matrix(rnorm(n*3,sd=sqrt(2)),n,3);w<-apply(v,2,cumsum)+e

 if(pz>5)for(j in seq_len(pz-5)){
  kj<-runif(1,.4,.6);zj0<-rnorm(1,sd=sqrt(2/(1-kj^2)));ezj<-rnorm(n,sd=sqrt(2));zj<-numeric(n);last<-zj0
  for(t in seq_len(n)){zj[t]<-kj*last+ezj[t];last<-zj[t]}
  kappa<-c(kappa,kj);z0<-c(z0,zj0);ez<-cbind(ez,ezj);z<-cbind(z,zj)
 }

 if(pw>3)for(j in seq_len(pw-3)){
  vj<-rnorm(n,sd=sqrt(2));ej<-rnorm(n,sd=sqrt(2));v<-cbind(v,vj);e<-cbind(e,ej);w<-cbind(w,cumsum(vj)+ej)
 }
 ar_e<-rnorm(n,sd=sqrt(2));u0<-rnorm(1,sd=sqrt(2));u<-numeric(n);last<-u0
 for(t in seq_len(n)){u[t]<-p$rho*last+sqrt(1-p$rho^2)*ar_e[t];last<-u[t]}
 B<-matrix(0,n,pz+pw);B[1:(b-1),1:5]<-matrix(p$zscale*c(1,.5,.75,1,0),b-1,5,byrow=TRUE);B[b:n,1:5]<-matrix(p$zscale*c(.5,1,1.25,.5,0),n-b+1,5,byrow=TRUE);B[,pz+3]<-c(rep(p$wcoef[1],b-1),rep(p$wcoef[2],n-b+1));X<-unname(cbind(z,w));y<-rowSums(X*B)+u
 list(y=y,X=X,truth=B,breaks=b,intercept=numeric(n),support=c(1L,2L,3L,4L,pz+3L))
}
design_s<-function(){
 n<-600L;pz<-60L;p<-pz+12L;burn<-150L
 rz<-.45
 S<-outer(seq_len(pz),seq_len(pz),function(i,j)rz^abs(i-j))
 zz<-matrix(rnorm((n+burn)*pz),n+burn,pz)%*%chol(S)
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
 support<-which(colSums(abs(B))>0)
 stopifnot(identical(dim(X),c(600L,72L)),identical(support,c(2L,7L,13L,19L,61L,65L)),S[36,37]==rz)
 list(y=y,X=X,truth=truth,coefficients=B,breaks=breaks,support=support)
}

design_v<-function(){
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
 list(y=y,X=X,truth=truth,coefficients=B,breaks=breaks,support=which(colSums(abs(B))>0))
}

design24<-function(){
 n<-400L
 ar<-function(p){init<-rnorm(p);innov<-matrix(rnorm(n*p,sd=sqrt(.91)),n,p);v<-matrix(0,n,p);v[1,]<-.3*init+innov[1,];for(i in 2:n)v[i,]<-.3*v[i-1,]+innov[i,];list(value=v,initial=init,innov=innov)}
 z<-ar(20);e<-ar(20);vi<-matrix(rnorm(n*5),n,5);F<-apply(vi,2,cumsum);u<-ar(1);Q<-matrix(0,20,5);for(k in 1:5)Q[(4*k-3):(4*k),k]<-.5
 X<-cbind(z$value,F%*%t(Q)+e$value);truth<-matrix(0,n,40);truth[,c(1,2,21,22)]<-matrix(c(1,.5,.5,-.5),n,4,byrow=TRUE)
 stopifnot(max(abs(crossprod(Q)-diag(5)))<1e-14,max(abs(Q%*%rep(0,5)))==0,max(abs(crossprod(Q,truth[1,21:40])))<1e-14)
 lapply(c('A','B','AB'),function(design){
  beta<-truth;a<-numeric(n);if(design%in%c('B','AB'))beta[201:n,1]<-2;if(design%in%c('A','AB'))a[201:n]<-1
  y<-a+rowSums(X*beta)+as.numeric(u$value);br<-if(design%in%c('B','AB'))201L else integer()
  list(y=y,X=X,truth=beta,intercept=a,breaks=br,support=c(1L,2L,21L,22L))
 })
}
