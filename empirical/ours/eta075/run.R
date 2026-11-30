args<-commandArgs(TRUE); out<-args[1]; host<-args[2]; workers<-as.integer(args[3])
library(jsonlite);library(parallel);library(digest)
root<-'/root/ours_no_IC1_Table4_20261119'; base<-file.path(root,'snapshot','ours_drop17_branch')
INCLUDE_INTERCEPT<-FALSE
source(file.path(root,'snapshot','calendar_core.R'));source(file.path(base,'drop17_pairs.R'));source(file.path(base,'ours_adapter.R'));source(file.path(root,'joint_core_noIC1.R'))
stopifnot(isTRUE(all.equal(as.numeric(candidates_new),seq(1.75,2.30,.05))))
defs<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('forecast')),as.list(parse(file.path(root,'run.R'))))
stopifnot(length(defs)==1L);eval(defs[[1]])
dat<-read_calendar(file.path(root,'snapshot','input','calendar_interpolated.csv'))
ctrl<-read.csv(file.path(out,'control050.csv'));stopifnot(nrow(ctrl)==1224L,!anyDuplicated(ctrl$i)); ctrl$fallback<-tolower(ctrl$fallback)=='true'
cache<-read.csv(file.path(out,"cache.csv")); stopifnot(nrow(cache)==11016L); by_id<-split(cache,cache$i); stopifnot(length(by_id)==1224L)
fs<-sort(list.files(file.path(root,'fits'),pattern='[.]rds$',full.names=TRUE));n<-if(host=='471')408L else 816L;stopifnot(length(fs)==n)
dir.create(file.path(out,'results'),showWarnings=FALSE)
f<-function(path){
 a<-readRDS(path);j<-a$job; z<-a$fit;b<-a$answer;i<-as.integer(b$i);control<-ctrl[match(i,ctrl$i),,drop=FALSE]
 stopifnot(b$status=='computed',isTRUE(z$IC1$disabled), as.integer(host=='471')==as.integer(i%%3L==0L))
 dest<-file.path(out,'results',sprintf('%04d.csv',i));if(file.exists(dest))return(TRUE)
 order<-z$path$order;K<-length(order);d<--diff(z$rss);rho<-z$rho
 stopifnot(K>0L,length(d)==K,is.finite(rho),rho>0,all(is.finite(d)),all(d>= -1e-6),identical(as.integer(sort(head(order,z$ratio$q))),as.integer(z$fit$breaks)),isTRUE(all.equal(rho,z$hcv$a1*sqrt(as.integer(j$n_train))/10,tolerance=1e-13)))
 R<-if(K>1L)(d[-1]+rho)/(d[-K]+rho) else numeric();stopifnot(all(is.finite(R)),all(d+rho>0))
 tags<-74L:84L; qs<-vapply(tags,function(e)max(c(0L,which(R<=e/100))),integer(1L)); q50<-max(c(0L,which(R<=.50))); ca<-by_id[[as.character(i)]]; stopifnot(nrow(ca)==9L,all(ca$status=='computed'),all(ca$K==K),all(ca$h==b$h),all(ca$origin==b$rolling_origin),all(ca$target==b$target),all(abs(ca$actual-b$actual)<1e-14),q50==ca$q[ca$eta==50L],all(vapply(ca$eta,function(e)max(c(0L,which(R<=e/100))),integer(1L))==ca$q))
 oldq<-length(z$fit$breaks)
 stopifnot(oldq==(if(q50>0L)q50 else K),isTRUE(z$ratio$fallback)==(q50==0L),q50==control$new_break_count,oldq==control$old_break_count,K==control$path_size,b$h==control$h,b$rolling_origin==control$origin,b$target==control$target,abs(b$actual-control$actual)<1e-14,abs(b$prediction-control$old)<1e-12,isTRUE(z$ratio$fallback)==control$fallback)
 setp<-function(){
  p<-make_ours_drop17_pairs(dat,j$target,as.integer(j$h));assert_information_set(p)
  stopifnot(p$actual==b$actual,p$training_pairs==j$n_train,p$train_response_cutoff==j$train_response_cutoff)
  p
 }
 p<-setp()
 doq<-function(q,force=FALSE){
  bp<-sort(head(order,q));w<-latest_regime(p,bp)
  if(!w$feasible)return(list(status='infeasible_latest_regime',prediction=NA_real_,a2=NA_real_,support_size=NA_integer_,latest_months=w$months,source='guard',detail=''))
  cc<-ca[ca$q==q,,drop=FALSE]
  if(nrow(cc)>0L){stopifnot(w$months==cc$latest_months[1],all(cc$prediction==cc$prediction[1]));return(list(status='computed',prediction=cc$prediction[1],a2=cc$a2[1],support_size=cc$support_size[1],latest_months=w$months,source='prior_scan_cache',detail=''))}
  if(!force&&q==oldq)return(list(status='computed',prediction=b$prediction,a2=tail(b$a2,1),support_size=length(b$support),latest_months=w$months,source='archive_old_q',detail=''))
  if(!force&&q==q50)return(list(status='computed',prediction=control$new,a2=control$new_a2,support_size=control$new_support_size,latest_months=w$months,source='archive_eta050',detail=''))
  tryCatch({
    RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(as.integer(j$seed))
    pre<-list(breaks=bp,screen=z$path$selected,actual=list());cv<-reference_cv(p$y,p$x,pre)
    fit<-final32(p$y,p$x,list(prefix=pre,stage3=cv)); stopifnot(identical(as.integer(fit$breaks),as.integer(bp)))
    rr<-tail(fit$regimes,1)[[1]];stopifnot(rr$fit$intercept==0);sel<-rr$selected
    pred<-forecast(p$x[w$rows,sel,drop=FALSE],p$y[w$rows],p$xp[sel])$prediction
    stopifnot(is.finite(pred));list(status='computed',prediction=pred,a2=tail(cv$a2,1),support_size=length(sel),latest_months=w$months,source='refit',detail='')
  },error=function(e)list(status='fit_error',prediction=NA_real_,a2=NA_real_,support_size=NA_integer_,latest_months=w$months,source='refit',detail=conditionMessage(e)))
 }
 audit<-FALSE
 if(audit){re<-doq(q50,TRUE); stopifnot(re$status=='computed',abs(re$prediction-control$new)<1e-11)}
 uq<-unique(qs); fits<-lapply(uq,doq)
 s<-do.call(rbind,lapply(fits[match(qs,uq)],as.data.frame)); x<-cbind(data.frame(i=i,h=b$h,origin=b$rolling_origin,target=b$target,actual=b$actual,eta=tags,old_q=oldq,q=qs,K=K,ah=z$hcv$ah,Ch=z$hcv$Ch,a1=z$hcv$a1,rho=rho,min_ratio=if(length(R))min(R)else NA_real_,sample_control_refit=audit),s)
 tmp<-paste0(dest,'.tmp');write.csv(x,tmp,row.names=FALSE);stopifnot(file.rename(tmp,dest));TRUE
}
for(batch in split(fs,ceiling(seq_along(fs)/(workers*3L)))) {
 x<-mclapply(batch,f,mc.cores=min(workers,length(batch)),mc.preschedule=TRUE,mc.set.seed=FALSE)
 if(!all(vapply(x,isTRUE,logical(1L)))){print(x[!vapply(x,isTRUE,logical(1L))]);stop('unexpected failed origin')}
 cat('PROGRESS',length(list.files(file.path(out,'results'),pattern='[.]csv$')),n,'\n');flush.console()
}
stopifnot(length(list.files(file.path(out,'results'),pattern='[.]csv$'))==n)



