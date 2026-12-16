load_engine<-function(root,config,dat){
 e<-new.env(parent=globalenv());e$base<-root


 e$source<-local({engine<-e;function(file,...)sys.source(file,envir=engine)})
 sys.source(file.path(root,'joint_core.R'),envir=e)
 if(config$screen!='sics'){
  supplied<-if(config$screen=='oracle')as.integer(which(colSums(abs(dat$truth))>0))else seq_len(ncol(dat$X))
  if(config$screen=='oracle')stopifnot(identical(supplied,as.integer(sort(dat$support))))
  e$ADAPTER_SUPPORT<-supplied
  evalq({
   screen30<-function(y,X)list(d=length(ADAPTER_SUPPORT),selected=ADAPTER_SUPPORT,adapter_fixed_support=TRUE)
   new_sics<-function(y,X,d){stopifnot(d==length(ADAPTER_SUPPORT),all(ADAPTER_SUPPORT<=ncol(X)));list(selected=ADAPTER_SUPPORT,adapter_fixed_support=TRUE)}
  },envir=e)
 }

 e$score_cache<-new.env(parent=emptyenv())
 e
}

derive_no_ic2<-function(e,dat,a){
 p<-a$path;p$order<-a$fit$breaks
 f<-e$prefix_fit(dat$y,dat$X,p,length(p$order));f$screen<-p$selected
 stopifnot(identical(as.integer(f$breaks),as.integer(a$fit$breaks)))
 f
}
