source('code/base_engine.R')
arms_for<-function(sc){stopifnot(sc==1L);c('A','B')}
fit_matched<-function(dat,A){
 if(is.null(A$prefix))return(list(ok=FALSE,error='MATCHED_A_PREFIX_UNAVAILABLE'))
 prefix<-prefix18(dat$y,dat$X,A$stage2$parameter,new.env(parent=emptyenv()),'D',dat$support,'split')
 stopifnot(identical(prefix$preliminary,A$prefix$preliminary),identical(prefix$screen,A$prefix$screen),identical(prefix$breaks,A$prefix$preliminary))
 s3<-tryCatch(reference_cv(dat$y,dat$X,prefix),error=function(e)list(failed=TRUE,error=conditionMessage(e)))
 base<-list(screen=A$screen,stage2=A$stage2,prefix=prefix,stage3=s3,branch='G',reuse='A screen and stage2 tuning; omit IC1, refit conditional stage3')
 if(isTRUE(s3$failed))return(c(list(ok=FALSE,error=s3$error),base))
 c(list(ok=TRUE,fit=final32(dat$y,dat$X,list(prefix=prefix,stage3=s3))),base)
}
expected_errors<-c('MATCHED_A_PREFIX_UNAVAILABLE','NO_VALID_CV_CANDIDATE','NO_LEGAL_CANDIDATES_FIXED_D','NO_CANDIDATES_ABOVE_PENALTY_FLOOR','SICS rank failure','SICS degenerate sample','Initial IC infeasible','IC2_OLS_FAILED','EMPTY_FIXED_REGIME_VALIDATION','INVALID_IC2_VALIDATION','PREFIX_OLS_INFEASIBLE','ALTERNATIVE_LOCAL_OLS_INFEASIBLE','NORMALIZED_CONTRAST_ZERO_RSS','budget_exhausted','local_sample_size','local_rank')

dgp_ic1<-function(scenario,rep,development=FALSE){
 stopifnot(scenario==1L,rep%in%1:200)
 path<-file.path('base_inputs',sprintf('%s_s1_n%03d.rds',if(development)'development'else'production',rep))
 manifest<-jsonlite::fromJSON('plans/BASE_INPUT_MANIFEST.json');sha<-digest(file=path,algo='sha256')
 stopifnot(sha==manifest[[basename(path)]])
 dat<-read18(path);stopifnot(dat$scenario==1L,dat$rep==rep,dat$development==development,ncol(dat$X)==48L)
 seed<-(if(development)225019000L else 225029000L)+rep
 RNGkind("L'Ecuyer-CMRG",'Inversion','Rejection');set.seed(seed);initial<-.Random.seed
 innovations<-matrix(rnorm(750L*24L),750L,24L)%*%chol(outer(1:24,1:24,function(i,j).45^abs(i-j)))
 added<-innovations;for(t in 2:750)added[t,]<-.3*added[t-1,]+sqrt(.91)*innovations[t,]
 dat$X<-cbind(dat$X,added[151:750,,drop=FALSE]);dat$truth<-cbind(dat$truth,matrix(0,600,24));dat$coefficients<-cbind(dat$coefficients,matrix(0,3,24))
 dat$extension<-list(p=72L,base_p=48L,seed=seed,rng_initial=initial,rng_final=.Random.seed,base_file_sha=sha,added_indices=49:72,group='highp_sics_20261029')
 dat
}
