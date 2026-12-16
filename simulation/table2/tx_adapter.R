# The wrapper used for the reported TX fits. The six author-supplied TX
# R files are dependency inputs, kept outside this repository.
rss_tx<-function(y,X){z<-crossprod(X,y);as.numeric(crossprod(y)-crossprod(z,ginv(crossprod(X))%*%z))}
replace_call<-function(expr,old,new){
 if(identical(expr,old))return(new)
 if(is.call(expr))for(j in seq_along(expr))if(!identical(expr[[j]],quote(expr=)))expr[j]<-list(replace_call(expr[[j]],old,new))
 expr
}
new_author_env<-function(dat,tx_sources){
 e<-new.env(parent=.GlobalEnv)
 for(f in c('eBIC.R','gBIC.R','cluster_point.R','epison_screening.R','agl.R','BA.R'))sys.source(file.path(tx_sources,f),envir=e)
 e$n<-nrow(dat$X);e$p<-ncol(dat$X);e$epison<-max(.05,1.5*e$p/e$n);e$dgp_type<-1L
 expanded<-matrix(0,e$n,e$n*e$p)
 for(j in seq_len(e$n))expanded[j:e$n,((j-1L)*e$p+1L):(j*e$p)]<-dat$X[j:e$n,,drop=FALSE]
 e$provided_data<-list(y=dat$y,X=expanded)
 e$dgp1<-eval(quote(function(...)provided_data),envir=e)
 e$solver_diagnostics<-list()
 e$gglasso<-eval(quote(function(...){
  fit<-gglasso::gglasso(...)
  solver_diagnostics[[length(solver_diagnostics)+1L]]<<-list(lambda=fit$lambda,df=fit$df,jerr=fit$jerr,npasses=fit$npasses,dimensions=dim(fit$beta),nonzero_coefficients=colSums(fit$beta!=0))
  fit
 }),envir=e)
  body(e$epison_screening)<-replace_call(body(e$epison_screening),quote({index=setdiff(index,c((indexnew-n*epison):(indexnew+n*epison)))})[[2]],quote({index=index[abs(index-indexnew)>n*epison]})[[2]])
  for(fname in c('epison_screening','gBIC','BA')){
   fun<-e[[fname]]
   for(variable in c('Xchoose','Xnew','Xleftnew','X')){
    old<-substitute(t(y)%*%(diag(n)-Z%*%ginv(t(Z)%*%Z)%*%t(Z))%*%y,list(Z=as.name(variable)))
    new<-substitute(rss_tx(y,Z),list(Z=as.name(variable)))
    body(fun)<-replace_call(body(fun),old,new)
   }
   e[[fname]]<-fun
  }
 e
}
tx_pce_fit <- function(dat, tx_seed, tx_sources) {
  e <- new_author_env(dat, tx_sources)
  set.seed(as.integer(tx_seed))
  screen <- e$epison_screening(1L)
  stopifnot(!anyDuplicated(screen$indexchoose))
  ag <- e$agl(screen)
  final <- e$BA(screen, ag$breakpoint, .05)
  stopifnot(length(final) >= 1L, 1 %in% final, all(is.finite(final)),
            all(final == as.integer(final)), all(final >= 1 & final <= e$n), !anyDuplicated(final))
  list(PCE = as.integer(length(setdiff(final, 1)) == length(dat$breaks)), breaks = setdiff(final, 1))
}
