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
foldid_vec <- function(TT,k) {
 seq.interval<-split(1:TT,ceiling(seq_along(1:TT)/(TT/k)));id<-rep(0,TT)
 for(j in 1:k)id[seq.interval[[j]]]<-j
 id
}
ms_select <- function(x,y) {
 f<-cv.glmnet(x,y,foldid=foldid_vec(nrow(x),10),intercept=INTERCEPT,standardize=TRUE,penalty.factor=rep(1,ncol(x)))
 b<-as.vector(coef(f,s=f$lambda.min))
 list(support=which(b[-1]!=0),selection_coef=b,lambda=f$lambda.min,foldid=foldid_vec(nrow(x),10))
}

post_ols <- function(x,y,xp,support) {
 support<-sort(unique(as.integer(support)));xx<-x[,support,drop=FALSE];xt<-as.numeric(xp[support]);D<-if(INTERCEPT)cbind(1,xx)else xx;dt<-if(INTERCEPT)c(1,xt)else xt
 if(!ncol(D))return(list(prediction=0,beta=numeric(),intercept=0,support=support,verification_error=0,fit_type='zero_prediction',identifiability=list(rank=0,columns=0,relative_residual=0,QR_gap=0,fit_gap=0)))
 sc<-sqrt(colSums(D^2));if(any(sc==0))sc[sc==0]<-1;a<-sweep(D,2,sc,'/');ap<-dt/sc;ss<-svd(a);tol<-max(dim(a))*.Machine$double.eps*max(ss$d);r<-sum(ss$d>tol)
 if(r==0){V<-matrix(numeric(),ncol(a),0);co<-rep(0,ncol(a))}else{V<-ss$v[,seq_len(r),drop=FALSE];co<-as.vector(V%*%(crossprod(ss$u[,seq_len(r),drop=FALSE],y)/ss$d[seq_len(r)]))}
 null<-as.vector(ap-ap%*%V%*%t(V));relative<-sqrt(sum(null^2))/max(1,sqrt(sum(ap^2)));pred<-sum(ap*co)
 qq<-qr(a,LAPACK=TRUE);basis<-qq$pivot[seq_len(r)];if(r){ref<-lm.fit(a[,basis,drop=FALSE],y)$coefficients;pred2<-sum(ap[basis]*ref);fitgap<-max(abs(a%*%co-a[,basis,drop=FALSE]%*%ref))}else{pred2<-0;fitgap<-0}
 gap<-abs(pred-pred2);LAST_OLS_DIAGNOSTIC<<-list(rank=r,columns=ncol(a),relative_residual=relative,QR_gap=gap,fit_gap=fitgap,rank_tol=tol,min_retained_singular=if(r)min(ss$d[seq_len(r)])else NA_real_,max_discarded_singular=if(r<length(ss$d))max(ss$d[(r+1):length(ss$d)])else 0,singular_values=ss$d,thresholds=list(relative=1e-10,prediction_gap=1e-9,training_gap=1e-9),support=support)
 if(relative>1e-10 || gap>1e-9 || fitgap>1e-9)stop('post_OLS_nonidentifiable_prediction')
 beta<-co/sc;list(prediction=pred,beta=if(INTERCEPT)beta[-1]else beta,intercept=if(INTERCEPT)beta[1]else 0,support=support,verification_error=gap,fit_type='OLS_identifiable_prediction',identifiability=LAST_OLS_DIAGNOSTIC)
}

run_ms <- function(pair) {
 if(pair$test_missing)return(list(status='unavailable_test_feature',test_feature=pair$test_feature))
 selection<-ms_select(pair$x,pair$y);fit<-post_ols(pair$x,pair$y,pair$xp,selection$support)
 c(list(status='computed',method='MS',support_names=pair$dictionary[selection$support],lambda=selection$lambda),fit)
}

tx_design <- function(x,points,intercept=INTERCEPT) {
 n<-nrow(x);points<-as.integer(points);stopifnot(length(points)>=1,points[1]==1,all(points>=1&points<=n))
 out<-do.call(cbind,lapply(points,function(b){z<-x;if(b>1)z[seq_len(b-1L),]<-0;z}))
 if(intercept)cbind(1,out)else out
}
tx_projection_rss <- function(y,design) {

 xy<-crossprod(design,y);rss<-as.numeric(crossprod(y)-crossprod(xy,MASS::ginv(crossprod(design))%*%xy))
 if(!is.finite(rss)||rss<=0)stop('TX_nonpositive_projection_RSS')
 rss
}
tx_ebic <- function(sigma,size,n,p)n*log(sigma)+size*p*log(n)

tx_initial_candidates <- function(n,radius) {
 j<-seq_len(n);j[abs(j-1L)>radius & abs(j-n)>radius]
}

tx_screen <- function(x,y,epsilon=2.5*ncol(x)/nrow(x)) {
 n<-nrow(x);p<-ncol(x);radius<-n*epsilon
 points<-1L;design<-tx_design(x,points);rss<-tx_projection_rss(y,design)/n
 ebic<-tx_ebic(rss,1L,n,p)
 candidates<-tx_initial_candidates(n,radius)

 while(length(candidates)>0&&length(points)<=n/p) {
  values<-vapply(candidates,function(b)tx_projection_rss(y,cbind(design,tx_design(x,c(1L,b),FALSE)[,(p+1):(2*p),drop=FALSE]))/n,numeric(1))
  chosen<-candidates[which.min(values)];value<-min(values)
  trial_ebic<-tx_ebic(value,length(points)+1L,n,p)
  accepted<-trial_ebic<=tail(ebic,1L)
  if(!accepted)break
  points<-c(points,chosen);design<-tx_design(x,points);ebic<-c(ebic,trial_ebic)

  candidates<-candidates[abs(candidates-chosen)>radius]
 }
 list(points=points)
}

tx_groups_to_breaks <- function(beta,index,p) {
 stopifnot(length(beta)==length(index)*p)
 active<-vapply(seq_along(index),function(k)any(beta[((k-1L)*p+1L):(k*p)]!=0),logical(1))

 sort(unique(c(1L,index[active&index!=1L])))
}
tx_agl <- function(x,y,index) {
 n<-nrow(x);p<-ncol(x);index<-as.integer(index)
 if(length(index)==1L)return(list(breaks=1L,index=index,lambda=numeric(),gbic=numeric()))
 full<-tx_design(x,index);coef<-as.vector(MASS::ginv(crossprod(full))%*%crossprod(full,y));if(INTERCEPT)coef<-coef[-1]
 xx<-if(INTERCEPT)full[,-1,drop=FALSE]else full
 weight<-vapply(seq_along(index),function(i)1/sqrt(sum(coef[((i-1)*p+1):(i*p)]^2)),numeric(1))
 if(any(!is.finite(weight)))stop('TX_AGL_nonfinite_weight')
 group<-rep(seq_along(index),each=p)
 fit1<-gglasso::gglasso(x=xx,y=y,group=group,pf=weight,loss='ls',intercept=INTERCEPT)
 lambda_max<-fit1$lambda[which(fit1$df==0)]
 if(!length(lambda_max)||any(!is.finite(lambda_max))||any(lambda_max<=0))stop('TX_AGL_no_zero_group_lambda')
 lambda<-exp(runif(50,min=log(.0001*lambda_max),max=log(lambda_max)))
 fit2<-gglasso::gglasso(x=xx,y=y,lambda=lambda,group=group,pf=weight,loss='ls',intercept=INTERCEPT)
 if(ncol(fit2$beta)!=50L)stop('TX_AGL_incomplete_lambda_path')
 bps<-lapply(seq_len(ncol(fit2$beta)),function(i)tx_groups_to_breaks(fit2$beta[,i],index,p))
 gbic<-vapply(bps,function(b){ds<-tx_design(x,b);log(tx_projection_rss(y,ds)/n)+log(n)*ncol(ds)/n},numeric(1))
 best<-which.min(gbic)
 list(breaks=bps[[best]],index=index,lambda=fit2$lambda,chosen_lambda=fit2$lambda[best],gbic=gbic,chosen=best,weights=weight)
}

tx_latest_regime <- function(pair,breaks,min_months=40L) {
 starts<-sort(unique(c(1L,as.integer(breaks))));stopifnot(all(starts>=1L&starts<=nrow(pair$x)))
 b<-tail(starts,1L);span<-pair$train_response_cutoff_month-pair$y_month[b]+1L
 list(start=b,break_date=pair$y_dates[b],calendar_months=span,rows=nrow(pair$x)-b+1L,
      eligible=span>=min_months,starts=starts,indices=seq.int(b,nrow(pair$x)))
}
run_tx <- function(pair) {
 if(pair$test_missing)return(list(status='unavailable_test_feature',test_feature=pair$test_feature))
 epsilon<-2.5*ncol(pair$x)/nrow(pair$x)
 if(epsilon>0.5){

  screen<-list(points=1L)
  agl<-list(breaks=1L)
 }else{screen<-tx_screen(pair$x,pair$y,epsilon);agl<-tx_agl(pair$x,pair$y,screen$points)}
 regime<-tx_latest_regime(pair,agl$breaks)
 details<-list(method='TX',screen=screen,agl=agl,regime=regime)
 if(!regime$eligible)return(c(list(status='infeasible_recent_regime_under_40_calendar_months'),details))
 ix<-regime$indices;x<-pair$x[ix,,drop=FALSE];y<-pair$y[ix]

 selcoef<-arm_alasso(x,y);support<-which(selcoef[-1]!=0)
 fit<-post_ols(x,y,pair$xp,support)
 c(list(status='computed',support_names=pair$dictionary[support],selection_coef=selcoef),details,fit)
}

arm_alasso<-function(x,y) {
 if(INTERCEPT){xc<-sweep(x,2,colMeans(x),'-');yc<-y-mean(y)}else{xc<-x;yc<-y}
 ols_coef<-as.vector(MASS::ginv(crossprod(xc))%*%crossprod(xc,yc))
 fit<-glmnet::cv.glmnet(x,y,penalty.factor=1/abs(ols_coef)^2,intercept=INTERCEPT,nfolds=5)
 as.vector(coef(fit,s='lambda.min'))
}
args<-as.integer(commandArgs(TRUE))
origins<-seq(as.Date('1990-01-01'),as.Date('2023-12-01'),by='month')
ids<-as.vector(outer(seq.int(args[1],args[2]),408L*(0:2),'+'))
data<-read_calendar(file("stdin"))
run<-function(i,method){
 h<-(i-1L)%/%408L+1L;j<-(i-1L)%%408L+1L;origin<-origins[j]
 target<-seq(origin,by='month',length.out=h)[h]
 p<-make_pairs(data,as.character(target),h);assert_information_set(p)
 INTERCEPT<<-FALSE
 a<-if(method=='MS')run_ms(p)else run_tx(p)
 if(!identical(a$status,'computed'))stop(method,' failed at ',origin,', h=',h,': ',a$status)
 ix<-if(method=='TX')a$regime$indices else seq_along(p$y)
 INTERCEPT<<-TRUE
 f<-post_ols(p$x[ix,,drop=FALSE],p$y[ix],p$xp,a$support)
 data.frame(method=method,rolling_origin=as.character(origin),h=h,target=as.character(target),
            actual=p$actual,prediction=f$prediction)
}

out<-do.call(rbind,lapply(c('MS','TX'),function(m)do.call(rbind,lapply(ids,run,method=m))))
write.table(out,stdout(),sep=",",row.names=FALSE)
