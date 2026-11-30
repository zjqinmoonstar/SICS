# Isolated adapter. Authority files remain byte-identical. This file defines functions only.
load_engine<-function(root,config,dat){
 e<-new.env(parent=globalenv());e$base<-root
 # Authority uses source() without local=TRUE. Redirect nested sources into
 # this engine so support overrides and caches genuinely stay arm-local.
 e$source<-local({engine<-e;function(file,...)sys.source(file,envir=engine)})
 sys.source(file.path(root,'joint_core.R'),envir=e)
 if(config$grid=='extended'||config$ratio=='none'){
  e$ADAPTER_AHS<-if(config$grid=='extended')seq(23,28.5,.5)else seq(5,12,.5)
  e$ADAPTER_RATIO_ENABLED<-config$ratio!='none'
  sys.source(file.path(root,'variant_joint_core.R'),envir=e)
 }
 if(config$screen!='sics'){
  supplied<-if(config$screen=='oracle')as.integer(which(colSums(abs(dat$truth))>0))else seq_len(ncol(dat$X))
  if(config$screen=='oracle')stopifnot(identical(supplied,as.integer(sort(dat$support))))
  e$ADAPTER_SUPPORT<-supplied
  evalq({
   screen30<-function(y,X)list(d=length(ADAPTER_SUPPORT),selected=ADAPTER_SUPPORT,adapter_fixed_support=TRUE)
   new_sics<-function(y,X,d){stopifnot(d==length(ADAPTER_SUPPORT),all(ADAPTER_SUPPORT<=ncol(X)));list(selected=ADAPTER_SUPPORT,adapter_fixed_support=TRUE)}
  },envir=e)
 }
 # A separate cache and trace for every engine/arm.
 e$score_cache<-new.env(parent=emptyenv());e$path_audit<-list();e$original_make_path<-e$make_path
 evalq({
  make_path<-function(y,X,d,ah,Ch){
   p<-original_make_path(y,X,d,ah,Ch)
   path_audit[[length(path_audit)+1L]]<<-list(n=length(y),d=d,ah=ah,Ch=Ch,h=p$h,screen=p$selected,order=p$order)
   p
  }
 },envir=e)
 e
}

derive_no_ic2<-function(e,dat,a){
 p<-a$path;p$order<-a$fit$breaks
 f<-e$prefix_fit(dat$y,dat$X,p,length(p$order));f$screen<-p$selected
 stopifnot(identical(as.integer(f$breaks),as.integer(a$fit$breaks)))
 f
}

derive_no_final_ratio<-function(e,dat,a){
 p<-a$path;rho<-a$rho;z<-dat$X[,p$selected,drop=FALSE]
 ic<-e$new_delete(sort(p$order),function(b)e$new_segment_rss(dat$y,z,b)+length(b)*rho)
 prefix<-list(breaks=ic$kept,screen=p$selected,actual=list())
 same<-identical(as.integer(ic$kept),as.integer(a$fit$breaks))
 a2<-if(same)a$a2cv else e$reference_cv(dat$y,dat$X,prefix)
 fit<-if(same)a$fit else e$final32(dat$y,dat$X,list(prefix=prefix,stage3=a2))
 ans<-a;ans$before<-sort(p$order);ans$IC1<-ic;ans$a2cv<-a2;ans$fit<-fit
 ans$ratio<-list(q=length(p$order),ratios=numeric(),disabled_at_final=TRUE)
 ans$conditional_final_ratio<-TRUE;ans$downstream_reused_after_partition_equality<-same
 ans
}
