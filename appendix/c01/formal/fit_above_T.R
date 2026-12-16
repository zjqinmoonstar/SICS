fit<-function(dat,fullcheck=FALSE){
 Z<-scale(dat$X);v<-as.numeric(scale(dat$y));n<-nrow(Z);p<-ncol(Z)
 K<-tcrossprod(Z)/(n-1);scores<-matrix(NA_real_,p,6);ranks<-integer(p)
 colnames(scores)<-c("ginv",paste0("ridge_",spec$lambda))
 for(j in seq_len(p)){
   e<-eigen(K-tcrossprod(Z[,j])/(n-1),symmetric=TRUE)
   keep<-e$values>max(e$values)*spec$tolerance
   proj<-as.numeric(crossprod(e$vectors,v))^2/(n-1)
   scores[j,1]<-sum(proj[keep]);ranks[j]<-sum(keep)
   ev<-pmax(0,e$values)
   for(k in seq_along(spec$lambda)){l<-spec$lambda[k];scores[j,k+1]<-sum(proj*ev/(ev+l))/(1+l)}
 }
 selected<-lapply(seq_len(ncol(scores)),function(k)head(order(scores[,k],method="radix"),24));names(selected)<-colnames(scores)
 truth<-which(colSums(dat$beta!=0)>0);stopifnot(length(truth)==12)
 # Independent complement SVD at each method's selection boundary and deterministic dispersed indices.
 ix<-if(fullcheck)seq_len(p)else sort(unique(c(1L,round(p/2),p,unlist(lapply(1:6,function(k)order(scores[,k])[24:25])))))
 errors<-numeric();actual<-numeric()
 for(j in ix){
   b<-svd(Z[,-j,drop=FALSE],nv=0);ev<-b$d^2/(n-1);proj<-as.numeric(crossprod(b$u,v))^2/(n-1)
   keep<-ev>max(ev)*spec$tolerance
   ref<-c(sum(proj[keep]),vapply(spec$lambda,function(l)sum(proj*ev/(ev+l))/(1+l),numeric(1)))
   errors<-c(errors,max(abs(ref-scores[j,])));stopifnot(sum(keep)==ranks[j])
   actual<-c(actual,cancor(Z[,-j,drop=FALSE],v)$cor[1]^2)
 }
 stopifnot(all(is.finite(scores)),max(errors)<1e-8)
 list(scores=scores,selected=selected,truth=truth,CR=vapply(selected,function(s)mean(truth%in%s),numeric(1)),rank=ranks,spread=apply(scores,2,function(s)diff(range(s))),boundary_gap=apply(scores,2,function(s)diff(sort(s)[24:25])),independent_check=list(indices=ix,max_error=max(errors),actual_cancor_range=range(actual)))
}
