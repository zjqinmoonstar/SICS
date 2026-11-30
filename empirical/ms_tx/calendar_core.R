suppressPackageStartupMessages({library(MASS);library(glmnet);library(gglasso);library(jsonlite);library(digest)})
# Data are ORIGINAL calendar-month X, not the old lagged-Z export.
read_calendar <- function(path) {
 d<-read.csv(path,check.names=FALSE); d$raw_month<-as.character(d$raw_month)
 features<-setdiff(names(d),c('raw_month','month_id','TARGET_Y'))
 list(dates=d$raw_month,month=as.integer(d$month_id),x=as.matrix(d[,features,drop=FALSE]),y=d$TARGET_Y,names=features)
}
make_pairs <- function(data,target,h) {
 target_index<-match(target,data$dates);stopifnot(length(target_index)==1L,!is.na(target_index),h%in%1:3)
 t0<-data$month[target_index];test_index<-match(t0-h,data$month)
 # Target calendar is tau. The available training response ends at tau-h;
 # with X(s) -> y(s+h), the last admissible training feature is tau-2h.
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
      information_protocol='target_tau_train_y_through_tau_minus_h_v2',
      train_response_cutoff=data$dates[match(y_cutoff,data$month)],train_response_cutoff_month=y_cutoff,
      train_feature_cutoff=data$dates[match(x_cutoff,data$month)],train_feature_cutoff_month=x_cutoff,
      test_feature_month=data$month[test_index])
 assert_information_set(pair);pair
}
assert_information_set <- function(pair) {
 stopifnot(identical(pair$information_protocol,'target_tau_train_y_through_tau_minus_h_v2'),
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
 support<-sort(unique(as.integer(support)));xx<-x[,support,drop=FALSE];xt<-as.numeric(xp[support]);n<-length(y)
 design<-if(INTERCEPT)cbind(1,xx)else xx;test<-if(INTERCEPT)c(1,xt)else xt
 if(!ncol(design))return(list(prediction=0,beta=numeric(),intercept=0,support=support,fit_type='zero_prediction',verification_error=0))
 scales<-sqrt(colSums(design^2));if(any(scales==0))stop('post_OLS_zero_column');a<-sweep(design,2,scales,'/');q<-qr(a,tol=max(dim(a))*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<ncol(a))stop('post_OLS_rank_deficient')
 coef<-as.vector(qr.coef(q,y))/scales;pred<-sum(test*coef)
 ref<-lm.fit(design,y)$coefficients;if(anyNA(ref))stop('post_OLS_reference_rank_deficient');err<-abs(pred-sum(test*ref));if(err>1e-8)stop('post_OLS_reference_disagreement')
 list(prediction=pred,beta=if(INTERCEPT)coef[-1]else coef,intercept=if(INTERCEPT)coef[1]else 0,support=support,fit_type=if(INTERCEPT)'OLS_with_intercept'else'OLS_without_intercept',verification_error=err,ols_rank=q$rank)
}
run_ms <- function(pair,seed) {
 if(pair$test_missing)return(list(status='unavailable_test_feature',reason='Original complete-case feature month is absent; no calendar compression or imputation.',test_feature=pair$test_feature))
 RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(seed)
 selection<-ms_select(pair$x,pair$y);fit<-post_ols(pair$x,pair$y,pair$xp,selection$support)
 c(list(status='computed',method='MS',support_names=pair$dictionary[selection$support],lambda=selection$lambda,seed=seed),fit)
}
