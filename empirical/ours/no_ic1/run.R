args<-commandArgs(TRUE);library(jsonlite);library(parallel);library(digest)
root<-args[1];workers<-as.integer(args[2]);host<-args[3];job_mode<-args[4];INCLUDE_INTERCEPT<-FALSE
source(file.path(root,'snapshot','calendar_core.R'));base<-file.path(root,'snapshot','ours_drop17_branch');source(file.path(base,'drop17_pairs.R'));source(file.path(base,'ours_adapter.R'));source(file.path(root,'joint_core_noIC1.R'));select_joint_noic1<-select_joint
cache<-readRDS(file.path(root,'cache.rds'));data<-read_calendar(file.path(root,'snapshot','input','calendar_interpolated.csv'));stopifnot(length(cache)==1224L,isTRUE(all.equal(as.numeric(candidates_new),seq(1.75,2.3,.05))))
dir.create(file.path(root,'results'),showWarnings=FALSE);dir.create(file.path(root,'fits'),showWarnings=FALSE)
forecast<-function(x,y,xp){D<-cbind(1,x);dp<-c(1,xp);sc<-sqrt(colSums(D^2));sc[sc==0]<-1;N<-sweep(D,2,sc,'/');np<-dp/sc;s<-svd(N);rank<-sum(s$d>max(dim(N))*.Machine$double.eps*max(s$d));V<-s$v[,seq_len(rank),drop=FALSE];null<-sqrt(sum((np-as.vector(np%*%V%*%t(V)))^2))/max(1,sqrt(sum(np^2)));co<-as.vector(V%*%(crossprod(s$u[,seq_len(rank),drop=FALSE],y)/s$d[seq_len(rank)]));pred<-sum(np*co);q<-qr(N,LAPACK=TRUE);k<-q$pivot[seq_len(rank)];ref<-lm.fit(N[,k,drop=FALSE],y)$coefficients;gap<-abs(pred-sum(np[k]*ref));stopifnot(null<1e-10,gap<1e-9);list(prediction=pred,rank=rank,columns=ncol(D),qr_gap=gap,rowspace_gap=null,beta=co/sc)}
run<-function(i){
 file<-file.path(root,'results',sprintf('%04d.json',i));if(file.exists(file))return(TRUE)
 cp<-cache[[i]];j<-cp$j;current_joint<-NULL;fit<-NULL;final<-NULL;start<-proc.time()[3]
 common<-list(i=i,method='Ours (no IC1)',rolling_origin=j$rolling_origin,h=as.integer(j$h),target=j$target,actual=cp$old_actual,seed=as.integer(j$seed),IC1_disabled_in_CV_and_final=TRUE)
 ans<-tryCatch({
  RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(as.integer(j$seed));p<-make_ours_drop17_pairs(data,j$target,as.integer(j$h));assert_information_set(p);stopifnot(p$actual==cp$old_actual,p$training_pairs==as.integer(j$n_train),p$train_response_cutoff==j$train_response_cutoff)
  screen30<<-function(y,X){if(length(y)==length(p$y)){stopifnot(identical(X,p$x),identical(y,p$y));return(cp$full_screen)};ix<-which(vapply(cp$hcv$outer,function(f)identical(y,p$y[f$train])&&identical(X,p$x[f$train,,drop=FALSE]),logical(1)));stopifnot(length(ix)>=1L);cp$hcv$training_screens[[ix[1]]]}
  select_joint<<-function(y,X,full_screen){current_joint<<-select_joint_noic1(y,X,full_screen);current_joint}
  guard<-function(bp){w<-latest_regime(p,bp);if(!w$feasible)stop(structure(list(message='LATEST_REGIME_UNDER_40_CALENDAR_MONTHS',call=NULL,window=w),class=c('ours_infeasible','error','condition')))}
  fit<-fit_A(list(y=p$y,X=p$x),regime_guard=guard);stopifnot(isTRUE(fit$IC1$disabled),identical(as.integer(fit$fit$breaks),as.integer(sort(head(fit$path$order,fit$ratio$q)))))
  w<-latest_regime(p,fit$fit$breaks);r<-tail(fit$fit$regimes,1)[[1]];stopifnot(r$fit$intercept==0,w$feasible);final<-forecast(p$x[w$rows,r$selected,drop=FALSE],p$y[w$rows],p$xp[r$selected])
  list(status='computed',prediction=final$prediction,support=as.integer(r$selected),support_names=p$dictionary[r$selected],breaks=as.integer(fit$fit$breaks),a2=fit$a2cv$a2,ah=fit$hcv$ah,Ch=fit$hcv$Ch,a1_multiplier=fit$hcv$a1/fit$hcv$a1_scale,effective_a1=fit$hcv$a1,rho=fit$rho,n_final=length(w$rows),latest_regime_months=w$months,qr_gap=final$qr_gap,rowspace_gap=final$rowspace_gap,rank=final$rank,columns=final$columns,cutoff=p$train_response_cutoff,test_feature=p$test_feature)
 },ours_infeasible=function(e)list(status='infeasible_latest_regime',reason=conditionMessage(e),window=e$window,ic1_summary=e$ic1_summary),error=function(e)list(status='failed_retained',reason=conditionMessage(e)))
 row<-c(common,ans,list(elapsed_seconds=unname(proc.time()[3]-start)));saveRDS(list(job=j,answer=row,fit=fit,final_prediction_fit=final,joint_CV=current_joint),file.path(root,'fits',sprintf('%04d.rds',i)));tmp<-paste0(file,'.tmp');write_json(row,tmp,auto_unbox=TRUE,digits=NA,null='null',na='null');stopifnot(file.rename(tmp,file));TRUE
}
idx<-which((seq_along(cache)%%3!=0)==(host=='066'))
if(job_mode=='pilot')idx<-which(vapply(cache,function(z)(z$j$rolling_origin%in%c('1990-03-01','2000-03-01')&&z$j$h==1)||(z$j$rolling_origin=='2020-06-01'),logical(1)))
stopifnot(all((idx%%3!=0)==(host=='066')))
if(host=='066')idx<-rev(idx)
cat('START',host,job_mode,length(idx),'\n');flush.console()
for(ch in split(idx,ceiling(seq_along(idx)/workers))){ans<-mclapply(ch,run,mc.cores=min(workers,length(ch)),mc.preschedule=FALSE,mc.set.seed=FALSE);cat('progress',length(list.files(file.path(root,'results'),pattern='json$')),'\n');flush.console()}
cat('COMPLETE\n')

