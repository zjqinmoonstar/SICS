# CV loss only. Every fit remains the frozen original acc_fit.
bc_parts <- function(squared,regime,K) {
 stopifnot(length(squared)==length(regime),K>=1L,all(regime%in%seq_len(K)),all(is.finite(squared)),all(squared>=0))
 counts<-vapply(seq_len(K),function(k)sum(regime==k),integer(1))
 sse<-vapply(seq_len(K),function(k)sum(squared[regime==k]),numeric(1))
 list(counts=counts,sse=sse,loss=if(any(counts==0L))Inf else mean(sse/counts),reason=if(any(counts==0L))'empty_validation_regime'else'')
}
bc_fold <- function(fit,squared,train_times,validation_times) {
 boundaries<-if(length(fit$breaks))vapply(fit$breaks,function(x)mean(train_times[c(x-1L,x)]),numeric(1))else numeric()
 bc_parts(squared,findInterval(validation_times,boundaries)+1L,length(fit$regimes))
}
bc_choose <- function(loss) {
 score<-rowMeans(loss);valid<-which(is.finite(score));if(!length(valid))return(NA_integer_)
 valid[which.min(score[valid])]
}
bc_cv <- function(y,X,grid=acc_grid(),use_cache=TRUE,progress=FALSE) {
 X<-as.matrix(X);n<-length(y);stopifnot(nrow(X)==n,all(is.finite(c(y,X))))
 plan<-acc_plan(n,ncol(X),grid);J<-nrow(plan$grid)
 losses<-matrix(Inf,J,5);errors<-matrix('',J,5);previous<-vector('list',J)
 balanced_loss<-matrix(Inf,J,5);regime_statistics<-replicate(5,vector('list',J),simplify=FALSE)
 distance_sum<-numeric(J);pairs<-integer(J)
 for(k in 1:5){
  f<-plan$folds[[k]];cache<-if(use_cache)new.env(parent=emptyenv())else NULL
  for(j in seq_len(J)){
   losses[j,k]<-tryCatch({
    fit<-acc_fit(y[f$train],X[f$train,,drop=FALSE],plan$domains[[k+1]][j,],cache)
    squared<-(y[f$validation]-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation))^2;prediction_sse<-sum(squared)
    part<-bc_fold(fit,squared,f$train,f$validation);balanced_loss[j,k]<-part$loss;regime_statistics[[k]][[j]]<-part
    compact<-dc_compact(fit,f$train)
    if(length(previous[[j]]))for(old in previous[[j]]){distance_sum[j]<-distance_sum[j]+dc_distance(compact,old,n);pairs[j]<-pairs[j]+1L}
    previous[[j]][[length(previous[[j]])+1L]]<-compact
    prediction_sse
   },error=function(e){errors[j,k]<<-conditionMessage(e);Inf})
   if(progress&&(j%%250==0||j==J)){cat('FOLD',k,'CANDIDATE',j,'OF',J,format(Sys.time()),'\n');flush.console()}
  }
  rm(cache);gc(FALSE)
 }
 stability<-ifelse(pairs==10L,distance_sum/10,Inf)
 choice<-dc_choose(losses,stability,vapply(plan$folds,function(f)length(f$validation),integer(1)))
 choice$balanced<-bc_choose(balanced_loss)
 scores<-rowSums(losses)/n;refits<-new.env(parent=emptyenv())
 refit<-function(j){
  if(length(j)!=1L||is.na(j))return(list(ok=FALSE,reason='all_candidates_failed'))
  key<-as.character(j);if(exists(key,refits,inherits=FALSE))return(get(key,refits))
  ans<-tryCatch({
   fit<-acc_fit(y,X,plan$domains[[1]][j,],new.env(parent=emptyenv()))
   checks<-lapply(1:5,function(k){f<-plan$folds[[k]]
    a<-acc_fit(y[f$train],X[f$train,,drop=FALSE],plan$domains[[k+1]][j,],new.env(parent=emptyenv()))
    stopifnot(identical(sum((y[f$validation]-acc_predict(a,X[f$validation,,drop=FALSE],f$train,f$validation))^2),losses[j,k]),
     identical(dc_compact(a,f$train),previous[[j]][[k]]),identical(bc_fold(a,(y[f$validation]-acc_predict(a,X[f$validation,,drop=FALSE],f$train,f$validation))^2,f$train,f$validation),regime_statistics[[k]][[j]]));a$actual})
   list(ok=TRUE,fit=fit,selected_index=j,theta=plan$domains[[1]][j,],cv_loss=scores[j],coefficient_stability=stability[j],fold_actual=checks)
  },error=function(e)list(ok=FALSE,reason='selected_refit_failed',detail=conditionMessage(e)))
  assign(key,ans,refits);ans
 }
 arms<-list(rss=refit(choice$rss),stability_1se=refit(choice$stable),balanced_validation_rss=refit(choice$balanced))
 list(arms=arms,scores=scores,fold_sse=losses,stability=stability,errors=errors,plan=plan,choice=choice,
  fold_balanced_loss=balanced_loss,fold_regime_statistics=regime_statistics,balanced_scores=rowMeans(balanced_loss),criterion='Minimum of fivefold average of within-estimated-regime validationMSE means. Training-only estimated boundaries;equal estimated-regime weight;no truth or full-data selection.')
}
