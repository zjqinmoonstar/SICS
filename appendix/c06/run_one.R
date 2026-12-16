# Archive: Major10 R06 20261026 round 04 DGP and current joint estimator 20261107. Retain unselected slope coefficients as zero for the manuscript RMSE.
args<-commandArgs(TRUE)
stopifnot(length(args)==3L)
base<-normalizePath(args[1],mustWork=TRUE)
rep<-as.integer(args[2]); rho<-as.numeric(args[3]);stopifnot(rep%in%1:200,rho%in%c(0,.3,.6,.9))
source(file.path(base,"dgp.R"))
dat<-c06_generate(rep,rho)
source(file.path(base,"joint_core.R"))
z<-fit_A(dat)
f<-z$fit
correct<-length(f$breaks)==length(dat$breaks)
sse<-NA_real_
if(correct){
 lo<-c(1L,dat$breaks)
 sse<-sum(vapply(seq_along(lo),function(i){
  rr<-f$regimes[[i]];est<-numeric(ncol(dat$X))
  est[rr$selected]<-rr$fit$beta
  sum((est-dat$truth[lo[i],])^2)
 },numeric(1)))
}
hd<-if(length(f$breaks)){d<-abs(outer(f$breaks,dat$breaks,'-'));100*max(apply(d,1,min),apply(d,2,min))/length(dat$y)}else NA_real_
cat(jsonlite::toJSON(list(rho=rho,rep=rep,CR=length(intersect(z$path$selected,dat$support))/length(dat$support),PCE=correct,HD=hd,SSE=sse),auto_unbox=TRUE,digits=17,na="null"),"\n")

