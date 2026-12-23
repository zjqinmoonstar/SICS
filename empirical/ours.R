suppressPackageStartupMessages({library(MASS);library(glmnet);library(gglasso);library(jsonlite);library(digest)})

read_calendar <- function(path) {
 d<-read.csv(path,check.names=FALSE); d$raw_month<-as.character(d$raw_month)
 features<-setdiff(names(d),c('raw_month','month_id','TARGET_Y'))
 list(dates=d$raw_month,month=as.integer(d$month_id),x=as.matrix(d[,features,drop=FALSE]),y=d$TARGET_Y,names=features)
}
make_pairs <- function(data,target,h) {
 target_index<-match(target,data$dates);stopifnot(length(target_index)==1L,!is.na(target_index),h%in%1:3)
 t0<-data$month[target_index];test_index<-match(t0-h,data$month)

 y_cutoff<-t0-h;x_cutoff<-t0-2L*h
 stopifnot(!is.na(test_index),!anyDuplicated(data$month),all(diff(data$month)>0L))
 candidate<-which(data$month<=x_cutoff);response_index<-match(data$month[candidate]+h,data$month)
 keep<-!is.na(response_index)&complete.cases(data$x[candidate,,drop=FALSE])&is.finite(data$y[response_index])
 ix<-candidate[keep];iy<-response_index[keep]
 stopifnot(length(ix)>=10L,all(data$month[iy]-data$month[ix]==h),all(data$month[iy]<=y_cutoff),all(data$month[ix]<=x_cutoff))
 pair<-list(x=data$x[ix,,drop=FALSE],y=data$y[iy],xp=data$x[test_index,,drop=TRUE],actual=data$y[target_index],
      x_dates=data$dates[ix],y_dates=data$dates[iy],x_month=data$month[ix],y_month=data$month[iy],
      target=target,target_month=t0,test_feature=data$dates[test_index],test_missing=!all(is.finite(data$x[test_index,])),
      training_pairs=length(ix),dictionary=data$names,h=h,
      train_response_cutoff=data$dates[match(y_cutoff,data$month)],train_response_cutoff_month=y_cutoff,
      train_feature_cutoff=data$dates[match(x_cutoff,data$month)],train_feature_cutoff_month=x_cutoff,
      test_feature_month=data$month[test_index])
 assert_information_set(pair);pair
}
assert_information_set <- function(pair) {
 stopifnot(
  pair$train_response_cutoff_month==pair$target_month-pair$h,
  pair$train_feature_cutoff_month==pair$target_month-2L*pair$h,
  pair$test_feature_month==pair$target_month-pair$h,
  all(pair$y_month<=pair$train_response_cutoff_month),all(pair$x_month<=pair$train_feature_cutoff_month),
  all(pair$y_month-pair$x_month==pair$h),nrow(pair$x)==length(pair$y),
  pair$training_pairs==length(pair$y),length(pair$y_dates)==length(pair$y),length(pair$x_dates)==length(pair$y),
  all(is.finite(pair$x)),all(is.finite(pair$y)))
 invisible(TRUE)
}

INCLUDE_INTERCEPT<-FALSE

candidates_new <- c(1.75,1.8,1.85,1.9,1.95,2.0,2.05,2.1,2.15,2.2,2.25,2.3)

new_ols <- function(y,X) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 if(nrow(X)!=n || n<=p+1L || any(!is.finite(c(y,X))))return(list(ok=FALSE,rss=Inf,reason='sample'))
 yc<-if(INCLUDE_INTERCEPT)y-mean(y)else y;xc<-if(INCLUDE_INTERCEPT)sweep(X,2,colMeans(X),'-')else X
 if(!p)return(list(ok=TRUE,rss=sum(yc^2),beta=numeric(),intercept=if(INCLUDE_INTERCEPT)mean(y)else 0))
 sc<-sqrt(colSums(xc^2));if(any(sc==0))return(list(ok=FALSE,rss=Inf,reason='rank'))
 z<-sweep(xc,2,sc,'/');q<-qr(z,tol=max(n,p)*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<p)return(list(ok=FALSE,rss=Inf,reason='rank'))
 b<-drop(qr.coef(q,yc))/sc
 list(ok=TRUE,rss=sum(qr.resid(q,yc)^2),beta=b,intercept=if(INCLUDE_INTERCEPT)mean(y)-sum(colMeans(X)*b)else 0)
}

new_sics <- function(y,X,d) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 stopifnot(nrow(X)==n,p<n,d>=1,d<=p,d==as.integer(d),all(is.finite(c(y,X))))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-');sc<-sqrt(colSums(xc^2))
 if(sum(yc^2)==0 || any(sc==0))stop('SICS degenerate sample')
 z<-sweep(xc,2,sc,'/');s<-svd(z)

 b<-drop(s$v%*%(crossprod(s$u,yc)/s$d));iv<-rowSums(sweep(s$v,2,s$d,'/')^2)
 gain<-b^2/iv;rss<-sum((yc-z%*%b)^2)
 list(selected=order(-gain,seq_len(p))[seq_len(d)],cc=1-(rss+gain)/sum(yc^2))
}

new_segment_rss <- function(y,X,breaks) {
 pts<-c(1L,sort(breaks),length(y)+1L)
 sum(vapply(seq_len(length(pts)-1L),function(i){ix<-seq.int(pts[i],pts[i+1L]-1L);new_ols(y[ix],X[ix,,drop=FALSE])$rss},numeric(1)))
}

new_delete <- function(initial,objective) {
 kept<-sort(initial);val<-objective(kept);if(!is.finite(val))stop('Initial IC infeasible')
 path<-list(list(kept=kept,ic=val))
 while(length(kept)) {
  v<-vapply(seq_along(kept),function(j)objective(kept[-j]),numeric(1));j<-which.min(v)
  if(!is.finite(v[j]) || v[j]>val)break
  kept<-kept[-j];val<-v[j];path[[length(path)+1L]]<-list(kept=kept,ic=val)
 }
 list(kept=kept,path=path)
}

lrs_select_scores <- function(centers, scores, h, M) {
  stopifnot(length(centers)==length(scores), length(h)==1L, h>=1L,
            h==as.integer(h), M>=1L, M==as.integer(M),
            !anyDuplicated(centers), all(is.finite(scores)))
  o<-order(centers); centers<-as.integer(centers[o]);scores<-scores[o]
  chosen<-integer(); available<-rep(TRUE,length(centers))
  for(k in seq_len(M)) {
    ix<-which(available)
    if(!length(ix))return(list(ok=FALSE,reason='budget_exhausted',order=chosen,
                               requested=M,achieved=length(chosen)))

    j<-ix[which.max(scores[ix])]; b<-centers[j]; chosen<-c(chosen,b)
    available[abs(centers-b)<h]<-FALSE
  }
  list(ok=TRUE,breaks=sort(chosen),order=chosen,requested=M,achieved=M)
}

lrs_candidates <- function(y,X,h,M) {
  X<-as.matrix(X); n<-length(y); p<-ncol(X)
  stopifnot(nrow(X)==n,all(is.finite(y)),all(is.finite(X)),
            h>=1L,h==as.integer(h),M>=1L,M==as.integer(M))
  if(2*h>n || 2*h<=p+1L)return(list(ok=FALSE,reason='local_sample_size'))
  centers<-seq.int(h+1L,n+1L-h);scores<-numeric(length(centers))
  for(j in seq_along(centers)) {
    b<-centers[j]; ix<-seq.int(b-h,b+h-1L)
    z<-if(INCLUDE_INTERCEPT)cbind(1,X[ix,,drop=FALSE])else X[ix,,drop=FALSE]; norms<-sqrt(colSums(z^2))
    if(any(norms==0))return(list(ok=FALSE,reason='local_rank',center=b))

    z<-sweep(z,2,norms,'/'); tol<-max(dim(z))*.Machine$double.eps
    q<-qr(z,tol=tol,LAPACK=FALSE)
    if(q$rank<ncol(z))return(list(ok=FALSE,reason='local_rank',center=b))
    scores[j]<-sum(qr.resid(q,y[ix])^2)
  }
  ans<-lrs_select_scores(centers,scores,h,M)
  ans$centers<-centers;ans$scores<-scores;ans
}

acc_predict <- function(fit,X,train_times,validation_times) {
 boundaries<-if(length(fit$breaks))vapply(fit$breaks,function(b)mean(train_times[c(b-1L,b)]),numeric(1)) else numeric()
 regime<-findInterval(validation_times,boundaries)+1L
 vapply(seq_along(validation_times),function(i){r<-fit$regimes[[regime[i]]];r$fit$intercept+sum(X[i,r$selected]*r$fit$beta)},numeric(1))
}

fold30<-function(n,w){
 id<-((seq_len(n)-1L)%/%w)%%5L
 lapply(0:4,function(k){v<-which(id==k);list(train=setdiff(seq_len(n),v),validation=v)})
}

screen30<-function(y,X){
 n<-length(y);p<-ncol(X);ds<-intersect(seq.int(ceiling(2.5*log(n)),floor(5*log(n))),seq_len(p-1L));if(!length(ds))stop('EMPTY_SCREEN_GRID')
 ranks<-function(a)new_sics(y[a],X[a,,drop=FALSE],p)$selected
 scores<-rowMeans(sapply(c(1L,5L,10L),function(w){
  a<-which(((seq_len(n)-1L)%/%w)%%2L==0L)
  s<-ranks(a);t<-ranks(setdiff(seq_len(n),a))
  vapply(ds,function(k)(sum(s[1:k]%in%t[1:k])-k*k/p)/(k-k*k/p),numeric(1))
 }))
 list(d=ds[order(-scores,ds)[1L]])
}

pick30<-function(L,M,stage,pooled=L){
 good<-which(rowSums(is.finite(L)&L>=0)==ncol(L));if(!length(good))stop('NO_VALID_CV_CANDIDATE')
 if(stage==2L){s<-rowMeans(L);j<-good[order(s[good],M[good],good)[1L]]}else{
  s<-rep(Inf,nrow(L));for(jj in good){v<-L[jj,];m<-max(v);s[jj]<-if(m==0)0 else m*sqrt(mean((v/m)^2))}
  j<-good[order(s[good],rowMeans(pooled)[good],good)[1L]]
 };list(selected=j,eligible=good,scores=s)
}

segment_fit32<-function(y,X,selected,a2){

 training_n<-length(y);training_variance<-var(y)
 if(training_n<2L||!is.finite(training_variance)||training_variance<0)stop('INVALID_IC2_TRAINING_VARIANCE')
 a2_effective<-a2*training_variance;pen<-a2_effective*sqrt(training_n)
 vs<-new_delete(selected,function(g)new_ols(y,X[,g,drop=FALSE])$rss+length(g)*pen)
 fit<-new_ols(y,X[,vs$kept,drop=FALSE]);if(!isTRUE(fit$ok))stop('IC2_OLS_FAILED')
 list(selected=vs$kept,fit=fit,path=vs$path,penalty=pen,a2_base=a2,a2_effective=a2_effective,training_n=training_n,training_variance=training_variance)
}

predict32<-function(r,X)as.numeric(r$fit$intercept+X[,r$selected,drop=FALSE]%*%r$fit$beta)

final32<-function(y,X,z){
 f<-z$prefix;pts<-c(1L,f$breaks,length(y)+1L)
 f$regimes<-lapply(seq_len(length(pts)-1L),function(s){ids<-seq.int(pts[s],pts[s+1L]-1L);segment_fit32(y[ids],X[ids,,drop=FALSE],f$screen,z$stage3$a2[s])})
 f$actual$ni<-diff(pts);f$actual$omega2<-vapply(f$regimes,`[[`,numeric(1),'penalty');f
}

reference_cv<-function(y,X,prefix){
 candidates<-candidates_new;pts<-c(1L,prefix$breaks,length(y)+1L);K<-length(pts)-1L
 details<-vector('list',K);chosen<-numeric(K)
 for(s in seq_len(K)){
  ids<-seq.int(pts[s],pts[s+1L]-1L);fs<-fold30(length(ids),1L)
  SSE<-matrix(Inf,length(candidates),5);counts<-vapply(fs,function(f)length(f$validation),integer(1));errors<-matrix('',length(candidates),5)
  if(any(counts<=0))stop('EMPTY_FIXED_REGIME_VALIDATION')
  for(k in 1:5)for(j in seq_along(candidates))tryCatch({
   tr<-ids[fs[[k]]$train];va<-ids[fs[[k]]$validation]
   r<-segment_fit32(y[tr],X[tr,,drop=FALSE],prefix$screen,candidates[j])
   sq<-(y[va]-predict32(r,X[va,,drop=FALSE]))^2
   if(any(!is.finite(sq))||!is.finite(sum(sq)))stop('INVALID_IC2_VALIDATION')
   SSE[j,k]<-sum(sq)
  },error=function(e){errors[j,k]<<-conditionMessage(e)})
  L<-sweep(SSE,2,counts,'/');choice<-pick30(L,rep(1L,length(candidates)),3L,L)
  chosen[s]<-candidates[choice$selected]
  details[[s]]<-list(ids=ids,folds=fs,sse=SSE,counts=counts,loss=L,choice=choice,errors=errors,base_candidates=candidates,regime_training_variance=var(y[ids]),fold_training_variance=vapply(fs,function(f)var(y[ids[f$train]]),numeric(1)),fold_training_n=vapply(fs,function(f)length(f$train),integer(1)))
 }
 list(candidates=candidates,a2=chosen,breaks=prefix$breaks,screen=prefix$screen,details=details)
}

score_cache<-new.env(parent=emptyenv())
select_ch<-function(centers,scores,h,Ch,n){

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
  selected<-sort(new_sics(y,X,d)$selected);z<-X[,selected,drop=FALSE];scan<-lrs_candidates(y,z,h,1L)
  if(is.null(scan$centers)||is.null(scan$scores))stop('LOCAL_RSS_FAILED')
  v<-list(selected=selected,centers=scan$centers,scores=scan$scores);assign(key,v,envir=score_cache)
 }
 ord<-select_ch(v$centers,v$scores,h,Ch,n)
 list(order=ord,selected=v$selected,h=h,Ch=Ch)
}
path_rss<-function(y,X,path){
 z<-X[,path$selected,drop=FALSE]
 vapply(0:length(path$order),function(q)new_segment_rss(y,z,if(q)sort(path$order[seq_len(q)])else integer()),numeric(1))
}
ratio_count<-function(rss,rho){dd<--diff(rss);stopifnot(all(is.finite(dd)),all(dd>=-1e-6));r<-(dd[-1]+rho)/(dd[-length(dd)]+rho);low<-which(r<=.5)+1L;list(q=if(length(low))max(low)-1L else length(dd),ratios=r)}

select_1se <- function(grid,L,Q) {
 stopifnot(ncol(L)==10L,identical(dim(L),dim(Q)),nrow(grid)==nrow(L))
 good<-which(rowSums(is.finite(L))==10L)
 if(!length(good))stop('NO_VALID_JOINT_CANDIDATE')
 if(any(!is.finite(Q[good,,drop=FALSE])))stop('INVALID_FOLD_COMPLEXITY')
 scores<-rowMeans(L);complexity<-rowMeans(Q)
 best<-good[order(scores[good],grid$ah[good],grid$Ch[good],grid$a1[good])[1L]]
 tolerance<-sd(L[best,])/sqrt(10)
 eligible<-good[scores[good]<=scores[best]+tolerance]
 j<-eligible[order(complexity[eligible],scores[eligible],grid$ah[eligible],grid$Ch[eligible],grid$a1[eligible])[1L]]
 list(selected=j,min_loss_index=best,tolerance=tolerance,eligible=eligible,scores=scores,complexity=complexity)
}
origin_a1_scale<-function(y){v<-var(y);if(!is.finite(v)||v<=0)stop('INVALID_ORIGIN_VARIANCE');sqrt(length(y))*v}
select_joint<-function(y,X,full_screen){
 a1_scale<-origin_a1_scale(y)
 n<-length(y);outer<-c(fold30(n,5L),fold30(n,10L))

 screens<-lapply(outer,function(f)screen30(y[f$train],X[f$train,,drop=FALSE]))
 ds<-vapply(screens,function(s)s$d,integer(1));sizes<-vapply(outer,function(f)length(f$train),integer(1))
 ahs<-seq(5,12,.5);Chs<-seq(1.5,2,.1);a1s<-seq(.05,1,.05)*a1_scale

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
   for(j in ids)tryCatch({
    rho<-grid$a1[j]*sqrt(length(yy))/10;rc<-ratio_count(rss,rho);bp<-sort(head(pp$order,rc$q))
    if(!exists(as.character(rc$q),memo,inherits=FALSE)){
    pts<-c(1L,bp,length(yy)+1L);regs<-lapply(seq_len(length(pts)-1L),function(s){ix<-pts[s]:(pts[s+1L]-1L);fit<-new_ols(yy[ix],z[ix,,drop=FALSE]);if(!fit$ok)stop('OLS');list(selected=pp$selected,fit=fit)})
    fit<-list(breaks=bp,regimes=regs);prediction<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);loss<-mean((y[f$validation]-prediction)^2);stopifnot(is.finite(loss))
     assign(as.character(rc$q),loss,memo)
    }
    L[j,k]<-get(as.character(rc$q),memo);Q[j,k]<-length(bp)
   },error=function(e){errors[j,k]<<-conditionMessage(e)})
  }
 }
 choice<-select_1se(grid,L,Q)
 scores<-choice$scores;best<-choice$min_loss_index;tolerance<-choice$tolerance
 eligible<-choice$eligible;complexity<-choice$complexity;j<-choice$selected

 list(ah=grid$ah[j],Ch=grid$Ch[j],a1=grid$a1[j])
}

latest_regime <- function(pair,breaks) {
 n<-length(pair$y);bp<-sort(unique(as.integer(breaks)))
 stopifnot(all(bp>=2L & bp<=n),length(pair$y_month)==n)
 first<-if(length(bp))max(bp)else 1L
 span<-pair$train_response_cutoff_month-pair$y_month[first]+1L
 list(first=first,rows=seq.int(first,n),months=span,
      first_response=pair$y_dates[first],last_response=tail(pair$y_dates,1))
}

make_ours_drop17_pairs<-function(data,target,h){
 pair<-make_pairs(data,target,h)
 removed<-c('GS1','GS5','T1YFFM','T5YFFM','CP3Mx','FEDFUNDS','COMPAPFFx','AAA','TB3MS','AAAFFM','TB3SMFFM','TB6MS','TB6SMFFM','GS10','BAA','T10YFFM','BAAFFM')
 stopifnot(length(pair$dictionary)==121L,length(removed)==17L,all(removed%in%pair$dictionary))
 keep<-which(!pair$dictionary%in%removed)
 pair$x<-pair$x[,keep,drop=FALSE];pair$xp<-pair$xp[keep];pair$dictionary<-pair$dictionary[keep]
 stopifnot(ncol(pair$x)==104L)
 pair
}

forecast<-function(x,y,xp){D<-cbind(1,x);dp<-c(1,xp);sc<-sqrt(colSums(D^2));sc[sc==0]<-1;N<-sweep(D,2,sc,'/');np<-dp/sc;s<-svd(N);rank<-sum(s$d>max(dim(N))*.Machine$double.eps*max(s$d));V<-s$v[,seq_len(rank),drop=FALSE];null<-sqrt(sum((np-as.vector(np%*%V%*%t(V)))^2))/max(1,sqrt(sum(np^2)));co<-as.vector(V%*%(crossprod(s$u[,seq_len(rank),drop=FALSE],y)/s$d[seq_len(rank)]));pred<-sum(np*co);q<-qr(N,LAPACK=TRUE);k<-q$pivot[seq_len(rank)];ref<-lm.fit(N[,k,drop=FALSE],y)$coefficients;gap<-abs(pred-sum(np[k]*ref));stopifnot(null<1e-10,gap<1e-9);list(prediction=pred,rank=rank,columns=ncol(D),qr_gap=gap,rowspace_gap=null,beta=co/sc)}

args<-as.integer(commandArgs(TRUE))
origins<-seq(as.Date('1990-01-01'),as.Date('2023-12-01'),by='month')
ids<-as.vector(outer(seq.int(args[1],args[2]),408L*(0:2),'+'))
data<-read_calendar(file("stdin"))
n_origins<-length(origins)
run<-function(i){
 score_cache<<-new.env(parent=emptyenv())
 h<-(i-1L)%/%n_origins+1L;j<-(i-1L)%%n_origins+1L;origin<-origins[j]
 target<-seq(origin,by='month',length.out=h)[h]

 p<-make_ours_drop17_pairs(data,as.character(target),h);assert_information_set(p)
 d<-screen30(p$y,p$x);theta<-select_joint(p$y,p$x,d)
 path<-make_path(p$y,p$x,d$d,theta$ah,theta$Ch)
 rho<-theta$a1*sqrt(length(p$y))/10
 ratios<-ratio_count(path_rss(p$y,p$x,path),rho)$ratios
 q<-max(c(0L,which(ratios<=.75)))
 bp<-sort(head(path$order,q));w<-latest_regime(p,bp)

 pre<-list(breaks=bp,screen=path$selected,actual=list());cv<-reference_cv(p$y,p$x,pre)
 fit<-final32(p$y,p$x,list(prefix=pre,stage3=cv));z<-tail(fit$regimes,1)[[1]]
 stopifnot(identical(as.integer(fit$breaks),as.integer(bp)),z$fit$intercept==0)
 prediction<-forecast(p$x[w$rows,z$selected,drop=FALSE],p$y[w$rows],p$xp[z$selected])$prediction
 data.frame(method='Ours',rolling_origin=as.character(origin),h=h,target=as.character(target),
            actual=p$actual,prediction=prediction)
}
out<-do.call(rbind,lapply(ids,run))
write.table(out,stdout(),sep=",",row.names=FALSE)
