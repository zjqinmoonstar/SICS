# Load with base pointing at this isolated ours_branch; calendar_core.R must be loaded first.
source(file.path(base,'joint_core.R'))
latest_regime <- function(pair,breaks) {
 n<-length(pair$y);bp<-sort(unique(as.integer(breaks)))
 stopifnot(all(bp>=2L & bp<=n),length(pair$y_month)==n)
 first<-if(length(bp))max(bp)else 1L
 span<-pair$train_response_cutoff_month-pair$y_month[first]+1L
 list(first=first,rows=seq.int(first,n),months=span,feasible=span>=40L,
      first_response=pair$y_dates[first],last_response=tail(pair$y_dates,1))
}
run_ours <- function(pair,seed,allow_full_grid=FALSE) {
 if(pair$test_missing)return(list(status='unavailable_test_feature',method='Ours',test_feature=pair$test_feature))
 if(!isTRUE(allow_full_grid))stop('FULL_GRID_DISABLED_PENDING_PRODUCTION_GATE')
 RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(seed)
 # Scale fixed once at the complete paired origin, shared by outer folds.
 assert_information_set(pair)
 stopifnot(pair$training_pairs==length(pair$y),all(pair$y_month<=pair$train_response_cutoff_month))
 warnings<-character();window<-NULL
 answer<-tryCatch(withCallingHandlers({
  guard<-function(bp){window<<-latest_regime(pair,bp);if(!window$feasible)stop(structure(list(message='LATEST_REGIME_UNDER_40_CALENDAR_MONTHS',call=NULL),class=c('ours_infeasible','error','condition')))}
  fit<-fit_A(list(y=pair$y,X=pair$x),regime_guard=guard)
  stopifnot(fit$hcv$T_origin==pair$training_pairs,isTRUE(all.equal(fit$hcv$a1_scale,sqrt(length(pair$y))*var(pair$y))),isTRUE(all.equal(fit$rho,fit$hcv$a1*sqrt(length(pair$y))/10)))
  stopifnot(isTRUE(all.equal(fit$base_penalty,fit$hcv$a1*sqrt(length(pair$y)))),isTRUE(all.equal(fit$omega1,fit$base_penalty/20)))
  window<-latest_regime(pair,fit$fit$breaks);r<-tail(fit$fit$regimes,1)[[1]]
  # Already paired by h: do not shift again. Latest regime includes breakpoint row.
  check<-post_ols(pair$x[window$rows,,drop=FALSE],pair$y[window$rows],pair$xp,r$selected)
  prediction<-r$fit$intercept+sum(pair$xp[r$selected]*r$fit$beta)
  if(!is.finite(prediction)||abs(prediction-check$prediction)>1e-8)stop('OURS_FORECAST_OLS_REPLAY_MISMATCH')
  list(status='computed',method='Ours',prediction=prediction,verification_error=abs(prediction-check$prediction),
       support=r$selected,support_names=pair$dictionary[r$selected],window=window,
       theta=list(ah=fit$hcv$ah,Ch=fit$hcv$Ch,a1=fit$hcv$a1,k=fit$hcv$a1/fit$hcv$a1_scale,
       T_origin=fit$hcv$T_origin,origin_variance=var(pair$y),origin_scale=fit$hcv$a1_scale,base_penalty=fit$base_penalty,rho=fit$rho,omega1=fit$omega1,ratio_multiplier=fit$hcv$ratio_multiplier,ic1_multiplier=fit$hcv$ic1_multiplier),fit=fit)
 },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
 ours_infeasible=function(e)list(status='infeasible_latest_regime',method='Ours',reason=conditionMessage(e),window=window,ic1_summary=e$ic1_summary,theta=e$ic1_summary$theta),
 error=function(e)list(status='failed_retained',method='Ours',reason=conditionMessage(e),window=window))
 answer$seed<-seed;answer$warnings<-warnings;answer
}
