# Drop-in final OLS identifiability audit. Selection/regime/tuning code unchanged.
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

