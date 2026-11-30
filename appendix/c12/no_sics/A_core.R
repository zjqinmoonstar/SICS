args<-commandArgs(TRUE);base<-args[1];source(file.path(base,'vendor_r06.R'));library(jsonlite)
mode<-'nested'
score_cache<-new.env(parent=emptyenv())
select_ch<-function(centers,scores,h,Ch,n){
 # Submitted U(S,r): [s-r,s+r), includes boundaries 1,n.
 # Integer tenths avoid floating ambiguity at exact grid boundaries.
 ct<-10L*centers;radius<-as.integer(round(10*Ch))*h
 available<-rep(TRUE,length(centers))
 for(b in c(1L,n))available[ct>=10L*b-radius & ct<10L*b+radius]<-FALSE
 chosen<-integer()
 for(k in 1:10){ix<-which(available);if(!length(ix))break;j<-ix[which.max(scores[ix])];b<-centers[j];chosen<-c(chosen,b);available[ct>=10L*b-radius & ct<10L*b+radius]<-FALSE}
 chosen
}
make_path<-function(y,X,d,ah,Ch){
 n<-length(y);h<-as.integer(floor(ah*n^.2));if(2L*h<=d+1L||2L*h>n)stop('ILLEGAL_H')
 key<-digest::digest(list(y,X,d,h),algo='xxhash64')
 if(exists(key,envir=score_cache,inherits=FALSE))v<-get(key,envir=score_cache)else{
  selected<-new_sics(y,X,d)$selected;z<-X[,selected,drop=FALSE];scan<-lrs_candidates(y,z,h,1L)
  if(is.null(scan$centers)||is.null(scan$scores))stop('LOCAL_RSS_FAILED')
  v<-list(selected=selected,centers=scan$centers,scores=scan$scores);assign(key,v,envir=score_cache)
 }
 ord<-select_ch(v$centers,v$scores,h,Ch,n);if(!length(ord))stop('NO_SCAN_POINT')
 list(order=ord,selected=v$selected,h=h,Ch=Ch)
}
prefix_fit<-function(y,X,path,q){
 if(q>length(path$order))stop('PREFIX_EXHAUSTED')
 bp<-if(q)sort(path$order[seq_len(q)])else integer();pt<-c(1L,bp,length(y)+1L)
 regimes<-lapply(seq_len(length(pt)-1L),function(k){ix<-pt[k]:(pt[k+1L]-1L);f<-new_ols(y[ix],X[ix,path$selected,drop=FALSE]);if(!f$ok)stop('OLS_FAILED');list(selected=path$selected,fit=f)})
 list(breaks=bp,regimes=regimes)
}
path_rss<-function(y,X,path){
 z<-X[,path$selected,drop=FALSE]
 vapply(0:length(path$order),function(q){
  bp<-if(q)sort(path$order[seq_len(q)])else integer();pts<-c(1L,bp,length(y)+1L)
  sum(vapply(seq_len(length(pts)-1L),function(k){
   ix<-pts[k]:(pts[k+1L]-1L)
   if(length(ix)<=ncol(z)+1L)stop(sprintf('INVALID_ACTUAL_SEGMENT_SIZE:q=%d,segment=%d,n=%d,d=%d',q,k,length(ix),ncol(z)))
   f<-new_ols(y[ix],z[ix,,drop=FALSE])
   if(!isTRUE(f$ok)||!is.finite(f$rss))stop(sprintf('INVALID_ACTUAL_SEGMENT_OLS:q=%d,segment=%d,reason=%s',q,k,f$reason))
   f$rss
  },numeric(1)))
 },numeric(1))
}
ratio_count<-function(rss,rho){dd<--diff(rss);stopifnot(all(is.finite(dd)),all(dd>=-1e-6));r<-(dd[-1]+rho)/(dd[-length(dd)]+rho);low<-which(r<=.5)+1L;list(q=if(length(low))max(low)-1L else length(dd),ratios=r,fallback=!length(low))}
fold_loss<-function(y,X,f,path,q){fit<-prefix_fit(y[f$train],X[f$train,,drop=FALSE],path,q);p<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);mean((y[f$validation]-p)^2)}
match_count<-function(a,b,tolerance){
 a<-sort(a);b<-sort(b);i<-j<-1L;m<-0L
 while(i<=length(a)&&j<=length(b)){
  if(abs(a[i]-b[j])<=tolerance){m<-m+1L;i<-i+1L;j<-j+1L}else if(a[i]<b[j])i<-i+1L else j<-j+1L
 };m
}
select_h<-function(y,X,d,method,ahs=seq(5,12,.5),Chs=seq(1.5,2,.1)){
 n<-length(y);outer<-c(fold30(n,5L),fold30(n,10L));sizes<-c(n,vapply(outer,function(f)length(f$train),integer(1)))
 if(method=='nested')sizes<-c(sizes,unlist(lapply(outer,function(f)vapply(fold30(length(f$train),5L),function(g)length(g$train),integer(1)))))
 legal<-vapply(ahs,function(a)all(2L*floor(a*sizes^.2)>d+1L & 2*floor(a*sizes^.2)<=sizes),logical(1));ahs<-ahs[legal]
 if(!length(ahs))stop('NO_LEGAL_H')
 grid<-expand.grid(ah=ahs,Ch=Chs);ahs<-grid$ah;chs<-grid$Ch
 paths<-lapply(outer,function(f)lapply(seq_along(ahs),function(j)tryCatch(make_path(y[f$train],X[f$train,,drop=FALSE],d,ahs[j],chs[j]),error=function(e)NULL)))
 if(method=='stability'){
  scores<-rep(-Inf,length(ahs));tolerance<-sqrt(n)
  for(j in seq_along(ahs)){
   if(any(vapply(paths,function(p)is.null(p[[j]]),logical(1))))next
   mapped<-lapply(seq_along(outer),function(k){p<-paths[[k]][[j]]$order;tt<-outer[[k]]$train;(tt[p-1L]+tt[p])/2})
   pair<-combn(seq_along(mapped),2L);v<-numeric()
   for(k in seq_len(ncol(pair)))for(q in 1:10){a<-head(mapped[[pair[1,k]]],q);b<-head(mapped[[pair[2,k]]],q);v<-c(v,match_count(a,b,tolerance)/q)}
   scores[j]<-mean(v)
  }
  good<-which(is.finite(scores));if(!length(good))stop('NO_STABLE_H');j<-good[order(-scores[good],ahs[good],chs[good])[1]]
  list(ah=ahs[j],Ch=chs[j],grid=grid,scores=scores,selected=j,outer=outer,paths=lapply(paths,function(p)p[[j]]),tolerance=tolerance)
 }else{
  loss<-matrix(Inf,length(ahs),length(outer));chosen_q<-matrix(NA_integer_,length(ahs),length(outer))
  for(k in seq_along(outer)){
   f<-outer[[k]];yy<-y[f$train];xx<-X[f$train,,drop=FALSE];inner<-fold30(length(yy),5L)
   # Inner labels never use outer validation outcomes. q is chosen separately for each h.
   for(j in seq_along(ahs)){
    if(is.null(paths[[k]][[j]]))next
    il<-matrix(Inf,11L,5L)
    for(l in 1:5){g<-inner[[l]];p<-tryCatch(make_path(yy[g$train],xx[g$train,,drop=FALSE],d,ahs[j],chs[j]),error=function(e)NULL);if(is.null(p))next
     for(q in 0:min(10L,length(p$order)))il[q+1L,l]<-tryCatch(fold_loss(yy,xx,g,p,q),error=function(e)Inf)
    }
    good<-which(rowSums(is.finite(il))==5L);if(!length(good))next
    q<-good[order(rowMeans(il)[good],good)[1]]-1L;chosen_q[j,k]<-q
    loss[j,k]<-tryCatch(fold_loss(y,X,f,paths[[k]][[j]],q),error=function(e)Inf)
   }
  }
  scores<-rowMeans(loss);good<-which(is.finite(scores));if(!length(good))stop('NO_VALID_NESTED_H');j<-good[order(scores[good],ahs[good],chs[good])[1]]
  list(ah=ahs[j],Ch=chs[j],grid=grid,scores=scores,selected=j,loss=loss,chosen_q=chosen_q,outer=outer,paths=lapply(paths,function(p)p[[j]]))
 }
}
select_a1<-function(y,X,hcv,a1s=seq(2.5,13,1.5)){
 L<-matrix(Inf,length(a1s),length(hcv$outer))
 for(k in seq_along(hcv$outer)){f<-hcv$outer[[k]];p<-hcv$paths[[k]];rss<-path_rss(y[f$train],X[f$train,,drop=FALSE],p)
  for(j in seq_along(a1s))L[j,k]<-tryCatch({z<-ratio_count(rss,a1s[j]*sqrt(length(f$train)));fold_loss(y,X,f,p,z$q)},error=function(e)Inf)
 }
 scores<-rowMeans(L);good<-which(is.finite(scores));if(!length(good))stop('NO_VALID_A1')
 best<-good[order(scores[good],a1s[good])[1]]
 # Heuristic 1-SE tolerance across dependent validation folds; not an inferential CI.
 se<-sd(L[best,])/sqrt(ncol(L));eligible<-good[scores[good]<=scores[best]+se]
 Q<-matrix(NA_integer_,length(a1s),length(hcv$outer))
 for(k in seq_along(hcv$outer)){f<-hcv$outer[[k]];p<-hcv$paths[[k]];rss<-path_rss(y[f$train],X[f$train,,drop=FALSE],p)
  for(jj in eligible)Q[jj,k]<-ratio_count(rss,a1s[jj]*sqrt(length(f$train)))$q
 }
 complexity<-rowMeans(Q);j<-eligible[order(complexity[eligible],scores[eligible],a1s[eligible])[1]]
 list(a1=a1s[j],grid=a1s,loss=L,scores=scores,selected=j,min_loss_index=best,tolerance=se,eligible=eligible,fold_q=Q,complexity=complexity)
}


fit_A<-function(dat){T<-length(dat$y)
 phase<-'screen30';d<-screen30(dat$y,dat$X);phase<-'select h';hc<-select_h(dat$y,dat$X,d$d,mode)
 phase<-'select a1';ac<-select_a1(dat$y,dat$X,hc);phase<-'ratio'
 p<-make_path(dat$y,dat$X,d$d,hc$ah,hc$Ch);rss<-path_rss(dat$y,dat$X,p);rho<-ac$a1*sqrt(T);rc<-ratio_count(rss,rho);bp<-sort(head(p$order,rc$q))
 bp0<-bp
 phase<-'IC1';z<-dat$X[,p$selected,drop=FALSE];objective<-function(b)new_segment_rss(dat$y,z,b)+length(b)*rho
 ic1<-new_delete(bp0,objective);bp<-ic1$kept
 # Independent base-R QR reconstruction of the complete greedy deletion path.
 independent<-function(b){pt<-c(1L,sort(b),T+1L);sum(vapply(seq_len(length(pt)-1L),function(k){ix<-pt[k]:(pt[k+1L]-1L);a<-cbind(1,z[ix,,drop=FALSE]);q<-qr(a,tol=1e-10);stopifnot(q$rank==ncol(a));sum(qr.resid(q,dat$y[ix])^2)},numeric(1)))+length(b)*rho}
 current<-sort(bp0);indpath<-list(current)
 while(length(current)){v<-vapply(seq_along(current),function(j)independent(current[-j]),numeric(1));j<-which.min(v);if(v[j]>independent(current))break;current<-current[-j];indpath[[length(indpath)+1L]]<-current}
 stopifnot(identical(as.integer(current),as.integer(bp)),length(indpath)==length(ic1$path))
 for(k in seq_along(ic1$path))stopifnot(identical(as.integer(indpath[[k]]),as.integer(ic1$path[[k]]$kept)),abs(independent(indpath[[k]])-ic1$path[[k]]$ic)<1e-6+1e-8*abs(ic1$path[[k]]$ic))
 prefix<-list(breaks=bp,screen=p$selected,actual=list())
 phase<-'a2 CV';a2cv<-reference_cv(dat$y,dat$X,prefix);phase<-'IC2';fit<-final32(dat$y,dat$X,list(prefix=prefix,stage3=a2cv))

list(screen=d,hcv=hc,a1cv=ac,a2cv=a2cv,fit=fit,IC1=ic1,before=bp0,path=p,rss=rss,ratio=rc,rho=rho)}
