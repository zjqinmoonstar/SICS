generate16<-function(config,seed) {
 RNGkind('L\'Ecuyer-CMRG','Inversion','Rejection');set.seed(seed)
 n<-as.integer(config$T);stopifnot(n>=100L,n<=800L)
 pz<-20L;pw<-20L;p<-pz+pw;burn<-0L;N<-n
 r<-as.integer(config$design_round);scenario<-config$scenario
 rho<-c(.25,.55,.40)[r];crossrho<-if(scenario=='correlated') .6 else c(0,.15,.25)[r]
 if(!is.null(config$rho))rho<-config$rho
 if(!is.null(config$crossrho))crossrho<-config$crossrho
 ez0<-matrix(rnorm(N*pz),N,pz);ew0<-matrix(rnorm(N*pw),N,pw)
 vf<-matrix(rnorm(N*10L),N,10L);u0<-rnorm(N);taildf<-if(is.null(config$tail_df))5 else config$tail_df;tail0<-rt(N,df=taildf)
 # All stochastic sources are drawn in the same order, even in paired controls.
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
  # Preserve two sparse spreads while imposing a dense all-series equilibrium.
  q1<-q2<-numeric(pw);q1[1:2]<-c(1,-1)/sqrt(2);q2[3:4]<-c(1,-1)/sqrt(2)
  q3<-rep(1/sqrt(pw),pw)
  basis<-qr.Q(qr(cbind(q1,q2,q3,diag(pw))),complete=TRUE)
  Q<-readRDS(file.path(base,'Q_case19.rds')) # Frozen original deterministic basis; avoids platform QR reorientation.
 }
 W<-F%*%t(Q)+ew
 ids<-burn+seq_len(n);X<-cbind(Z[ids,,drop=FALSE],W[ids,,drop=FALSE])
 basefrac<-switch(as.character(r),'1'=c(.30,.70),'2'=c(.20,.70),'3'=c(.25,.65))
 breaks<-as.integer(floor(n*basefrac)+1L)
 if(scenario=='no_break')breaks<-integer()
 if(scenario%in%c('sign_balanced','sign_control'))breaks<-as.integer(n/2+1L)
 if(scenario=='sign_unbalanced')breaks<-as.integer(.30*n+1L)
 if(scenario=='irregular')breaks<-as.integer(floor(n*c(.18,.49,.79))+1L)
 if(scenario=='close'){gap<-if(is.null(config$close_gap))40 else config$close_gap;breaks<-as.integer(c(.45*n,.45*n+gap)+1L)}
 if(scenario%in%c('growing','fixed_control'))breaks<-as.integer(floor(seq_len(config$m)*n/(config$m+1L))+1L)
 A<-B<-numeric(p)
 # Positive and negative macro exposures plus two stationary price spreads.
 A[c(1,4,7)]<-c(.70,.55,-.60);B[c(1,4,7)]<-c(1.05,.85,-.35)
 A[pz+1:4]<-c(.55,-.55,.40,-.40);B[pz+1:4]<-c(.90,-.90,.65,-.65)
 if(r==2L){A[c(1,4,7)]<-c(.60,.75,-.45);B[c(1,4,7)]<-c(1.15,.25,-1.05);B[pz+1:4]<-c(1.05,-1.05,.80,-.80)}
 if(r==3L){A[c(1,4,7)]<-c(.80,.50,-.65);B[c(1,4,7)]<-c(.25,1.15,-.10);B[pz+1:4]<-c(1.05,-1.05,.80,-.80)}
 if(scenario=='entry_exit'){B[4]<-0;B[10]<-.75}
 if(scenario%in%c('sign_balanced','sign_unbalanced')){A[1]<-.8;B[1]<--.8}
 if(scenario=='sign_control'){A[1]<-.8;B[1]<-.8}
 if(scenario=='weak_coefficients'){v<-if(is.null(config$weak_scale)) .45 else config$weak_scale;A<-A*v;B<-B*v}
 if(scenario=='weak_breaks'){v<-if(is.null(config$jump_scale)) .25 else config$jump_scale;B<-A+v*(B-A)}
 if(scenario=='growing'&&!is.null(config$jump_scale))B<-A+config$jump_scale*(B-A)

 if(!is.null(config$coefficient_multiplier)){A<-A*config$coefficient_multiplier;B<-B*config$coefficient_multiplier}
 # Predictive cointegration is restricted to two sparse spreads.
 stopifnot(max(abs(t(Q)%*%A[pz+seq_len(pw)]))<1e-10,max(abs(t(Q)%*%B[pz+seq_len(pw)]))<1e-10)
 stopifnot(all(A[pz+5:20]==0),all(B[pz+5:20]==0),abs(sum(A[pz+seq_len(pw)]))<1e-10,abs(sum(B[pz+seq_len(pw)]))<1e-10)
 seg<-findInterval(seq_len(n),breaks)+1L
 truth<-t(vapply(seg,function(s)if(s%%2L==1L)A else B,numeric(p)))
 u<-u0[ids]
 if(scenario=='heavy_tail')u<-tail0[ids]*sqrt((taildf-2)/taildf)
 if(scenario=='heteroskedastic'){v<-config$hetero_weight;u<-u*sqrt(1-v+v*Z[ids,2]^2)}
 # Same noise variance scale in all rounds; no response rescaling to game IC.
 y<-rowSums(X*truth)+u
 stopifnot(N<=800L,nrow(X)==n,length(y)==n)
 list(X=X,y=y,truth=truth,breaks=breaks,support=which(colSums(truth!=0)>0),
      seed=seed,rng=RNGkind(),rng_end=.Random.seed,config=config,
      innovations_sha=digest(list(ez0=ez0,ew0=ew0,vf=vf,u0=u0,tail0=tail0),algo='sha256'),
      X_sha=digest(X,algo='sha256'),error_sha=digest(u,algo='sha256'),Q=Q,
      diagnostics=list(min_segment=min(diff(c(1L,breaks,n+1L))),signal_variance=var(rowSums(X*truth)),error_variance=var(u),true_union_size=length(which(colSums(truth!=0)>0)),dense_relation=if(scenario=='dense_cointegration')max(abs(colSums(Q)))else NA_real_))
}
