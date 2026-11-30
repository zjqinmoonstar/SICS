source(file.path(base,'vendor_r06.R'));library(jsonlite)
mode<-'nested'
score_cache<-new.env(parent=emptyenv())
select_ch<-function(centers,scores,h,Ch,n){
 # Submitted U(S,r): [s-r,s+r), includes boundaries 1,n.
 # Integer tenths avoid floating ambiguity at exact grid boundaries.
 ct<-10L*centers;radius<-as.integer(round(10*Ch))*h
 available<-rep(TRUE,length(centers))
 for(b in c(1L,n))available[ct>=10L*b-radius & ct<10L*b+radius]<-FALSE
 chosen<-integer()
 for(k in seq_len(as.integer(floor(log(n)^1.5)))){ix<-which(available);if(!length(ix))break;j<-ix[which.max(scores[ix])];b<-centers[j];chosen<-c(chosen,b);available[ct>=10L*b-radius & ct<10L*b+radius]<-FALSE}
 chosen
}
make_path<-function(y,X,d,ah,Ch){
 n<-length(y);h<-as.integer(floor(ah*n^.2));if(h<=d+1L||2L*h>n)stop('ILLEGAL_H')
 key<-digest::digest(list(y,X,d,h),algo='xxhash64')
 if(exists(key,envir=score_cache,inherits=FALSE))v<-get(key,envir=score_cache)else{
  selected<-new_sics(y,X,d)$selected;z<-X[,selected,drop=FALSE];scan<-lrs_candidates(y,z,h,1L)
  if(is.null(scan$centers)||is.null(scan$scores))stop('LOCAL_RSS_FAILED')
  v<-list(selected=selected,centers=scan$centers,scores=scan$scores);assign(key,v,envir=score_cache)
 }
 ord<-select_ch(v$centers,v$scores,h,Ch,n) # Empty admissible path is allowed: K=q=0.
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
 vapply(0:length(path$order),function(q)new_segment_rss(y,z,if(q)sort(path$order[seq_len(q)])else integer()),numeric(1))
}
ratio_count<-function(rss,rho){dd<--diff(rss);stopifnot(all(is.finite(dd)),all(dd>=-1e-6));r<-(dd[-1]+rho)/(dd[-length(dd)]+rho);low<-which(r<=.5)+1L;list(q=if(length(low))max(low)-1L else length(dd),ratios=r,fallback=!length(low))}
fold_loss<-function(y,X,f,path,q){fit<-prefix_fit(y[f$train],X[f$train,,drop=FALSE],path,q);p<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);mean((y[f$validation]-p)^2)}
# Historical nested/one-SE entrypoints intentionally excluded. Use joint_core.R fit_A.
