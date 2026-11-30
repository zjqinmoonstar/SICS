source(file.path(base,'A_core.R'))
source(file.path(base,'selector_1se.R'))
origin_a1_scale<-function(y){v<-var(y);if(!is.finite(v)||v<=0)stop('INVALID_ORIGIN_VARIANCE');sqrt(length(y))*v}
split_penalties_v5<-function(a1,n_fit){base_penalty<-a1*sqrt(n_fit);list(base_penalty=base_penalty,rho=base_penalty/10,omega1=base_penalty/20,ratio_multiplier=.1,ic1_multiplier=.05)}
select_joint<-function(y,X,full_screen){
 a1_scale<-origin_a1_scale(y)
 n<-length(y);outer<-c(fold30(n,5L),fold30(n,10L))
 # Each outer training sample selects d using only its own nested screen30 folds.
 screens<-lapply(outer,function(f)screen30(y[f$train],X[f$train,,drop=FALSE]))
 ds<-vapply(screens,function(s)s$d,integer(1));sizes<-vapply(outer,function(f)length(f$train),integer(1))
 ahs<-seq(5,12,.5);Chs<-seq(1.5,2,.1);a1s<-seq(.05,1,.05)*a1_scale
 # Only sample sizes actually used for RCRS, with their own screening dimensions.
 legal<-vapply(ahs,function(a)floor(a*n^.2)>full_screen$d+1L && 2*floor(a*n^.2)<=n && all(floor(a*sizes^.2)>ds+1L & 2*floor(a*sizes^.2)<=sizes),logical(1))
 ahs<-ahs[legal];if(!length(ahs))stop('NO_COMMON_LEGAL_JOINT_GRID')
 hg<-expand.grid(ah=ahs,Ch=Chs);grid<-expand.grid(hindex=seq_len(nrow(hg)),a1=a1s);grid$ah<-hg$ah[grid$hindex];grid$Ch<-hg$Ch[grid$hindex]
 L<-matrix(Inf,nrow(grid),length(outer));Q<-matrix(NA_integer_,nrow(grid),length(outer));errors<-matrix('',nrow(grid),length(outer))
 for(k in seq_along(outer)){
  f<-outer[[k]];stopifnot(!length(intersect(f$train,f$validation)),identical(sort(c(f$train,f$validation)),seq_len(n)))
  yy<-y[f$train];xx<-X[f$train,,drop=FALSE]
  for(hj in seq_len(nrow(hg))){
   pp<-tryCatch(make_path(yy,xx,ds[k],hg$ah[hj],hg$Ch[hj]),error=function(e)e)
   ids<-which(grid$hindex==hj)
   if(inherits(pp,'error')){errors[ids,k]<-conditionMessage(pp);next}
   rss<-path_rss(yy,xx,pp);z<-xx[,pp$selected,drop=FALSE];memo<-new.env(parent=emptyenv())
   rr<-function(bp){key<-paste0('bp:',paste(sort(bp),collapse=','));if(!exists(key,memo,inherits=FALSE))assign(key,new_segment_rss(yy,z,bp),memo);get(key,memo)}
   for(j in ids)tryCatch({
    pen<-split_penalties_v5(grid$a1[j],length(yy));rho<-pen$rho;omega1<-pen$omega1;rc<-ratio_count(rss,rho);bp<-sort(head(pp$order,rc$q));ic<-new_delete(bp,function(b)rr(b)+length(b)*omega1)
    pts<-c(1L,ic$kept,length(yy)+1L);regs<-lapply(seq_len(length(pts)-1L),function(s){ix<-pts[s]:(pts[s+1L]-1L);fit<-new_ols(yy[ix],z[ix,,drop=FALSE]);if(!fit$ok)stop('JOINT_POST_IC1_OLS_FAILED');list(selected=pp$selected,fit=fit)})
    fit<-list(breaks=ic$kept,regimes=regs);prediction<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);loss<-mean((y[f$validation]-prediction)^2);stopifnot(is.finite(loss))
    L[j,k]<-loss;Q[j,k]<-length(ic$kept)
   },error=function(e){errors[j,k]<<-conditionMessage(e)})
  }
 }
 choice<-select_1se(grid,L,Q)
 scores<-choice$scores;best<-choice$min_loss_index;tolerance<-choice$tolerance
 eligible<-choice$eligible;complexity<-choice$complexity;j<-choice$selected

 list(ratio_multiplier=.1,ic1_multiplier=.05,ah=grid$ah[j],Ch=grid$Ch[j],a1=grid$a1[j],a1_scale=a1_scale,origin_variance=var(y),T_origin=length(y),grid=grid,scores=scores,loss=L,fold_q=Q,complexity=complexity,errors=errors,selected=j,min_loss_index=best,tolerance=tolerance,eligible=eligible,outer=outer,training_screens=screens,training_d=ds)
}

fit_A<-function(dat,regime_guard=NULL){T<-length(dat$y)
 phase<-'screen30';d<-screen30(dat$y,dat$X);phase<-'joint CV';hc<-select_joint(dat$y,dat$X,d);ac<-hc;phase<-'ratio'
 p<-make_path(dat$y,dat$X,d$d,hc$ah,hc$Ch);rss<-path_rss(dat$y,dat$X,p);pen<-split_penalties_v5(ac$a1,T);base_penalty<-pen$base_penalty;rho<-pen$rho;omega1<-pen$omega1;rc<-ratio_count(rss,rho);bp<-sort(head(p$order,rc$q))
 bp0<-bp
 phase<-'IC1';z<-dat$X[,p$selected,drop=FALSE];objective<-function(b)new_segment_rss(dat$y,z,b)+length(b)*omega1
 ic1<-new_delete(bp0,objective);bp<-ic1$kept
 # Independent base-R QR reconstruction of the complete greedy deletion path.
 independent<-function(b){pt<-c(1L,sort(b),T+1L);sum(vapply(seq_len(length(pt)-1L),function(k){ix<-pt[k]:(pt[k+1L]-1L);zz<-z[ix,,drop=FALSE];if(INCLUDE_INTERCEPT)zz<-sweep(zz,2,colMeans(zz),'-');sc<-sqrt(colSums(zz^2));if(any(sc==0))stop('INDEPENDENT_AUDIT_ZERO_SCALE');aa<-sweep(zz,2,sc,'/');q<-qr(aa,tol=max(nrow(aa),ncol(aa))*.Machine$double.eps,LAPACK=FALSE);if(q$rank<ncol(aa))stop('INDEPENDENT_AUDIT_RANK_DISAGREEMENT');sum(qr.resid(q,if(INCLUDE_INTERCEPT)dat$y[ix]-mean(dat$y[ix])else dat$y[ix])^2)},numeric(1)))+length(b)*omega1}
 current<-sort(bp0);indpath<-list(current)
 while(length(current)){v<-vapply(seq_along(current),function(j)independent(current[-j]),numeric(1));j<-which.min(v);if(v[j]>independent(current))break;current<-current[-j];indpath[[length(indpath)+1L]]<-current}
 stopifnot(identical(as.integer(current),as.integer(bp)),length(indpath)==length(ic1$path))
 for(k in seq_along(ic1$path))stopifnot(identical(as.integer(indpath[[k]]),as.integer(ic1$path[[k]]$kept)),abs(independent(indpath[[k]])-ic1$path[[k]]$ic)<1e-6+1e-8*abs(ic1$path[[k]]$ic))
 prefix<-list(breaks=bp,screen=p$selected,actual=list())
 ic1_summary<-list(breaks=as.integer(bp),before=as.integer(bp0),base_penalty=base_penalty,rho=rho,omega1=omega1,IC1=ic1,theta=list(ah=hc$ah,Ch=hc$Ch,a1=hc$a1,k=hc$a1/hc$a1_scale,T_origin=T,origin_variance=var(dat$y),origin_scale=hc$a1_scale,base_penalty=base_penalty,rho=rho,omega1=omega1,ratio_multiplier=.1,ic1_multiplier=.05))
 if(!is.null(regime_guard))tryCatch(regime_guard(bp),ours_infeasible=function(e){e$ic1_summary<-ic1_summary;stop(e)})
 phase<-'a2 CV';a2cv<-reference_cv(dat$y,dat$X,prefix);phase<-'IC2';fit<-final32(dat$y,dat$X,list(prefix=prefix,stage3=a2cv))

list(screen=d,hcv=hc,a1cv=ac,a2cv=a2cv,fit=fit,IC1=ic1,before=bp0,path=p,rss=rss,ratio=rc,base_penalty=base_penalty,rho=rho,omega1=omega1)}
