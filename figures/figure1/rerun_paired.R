args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out<-normalizePath(args[1],mustWork=TRUE)
legacy<-file.path(out,"legacy_Plot_Section_2_1.R")
src<-readLines(legacy,encoding="bytes",warn=FALSE)
stopifnot(grepl("p_z <- ceiling",src[83],fixed=TRUE),grepl("Y <- as.matrix",src[189],fixed=TRUE),
          grepl("$cor",src[200],fixed=TRUE))
fragment<-gsub("#.*","",src[83:189],useBytes=TRUE)
body_code<-parse(text=fragment)
library(MASS)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261122L)
nrep<-100L; n<-600L; p<-144L
probe<-c(1L,50L,100L)
raw<-sq<-pear<-matrix(NA_real_,nrow=p,ncol=nrep)
delta<-setNames(numeric(length(probe)),probe)
generate<-function(){
 num_samples<-600L; j_p<-4L; r_F<-(2L+j_p)*ceiling(log(num_samples)); break_dis<-4L
 eval(body_code,environment())
 stopifnot(p_z==72L,p_w==72L,p==144L,r_F==42L,
           identical(as.integer(break_points),c(150L,300L,450L)),
           identical(as.integer(active_sta),c(15L,29L,44L,58L)),
           identical(as.integer(active_coint_w),73L:80L),
           identical(dim(X),c(144L,600L)),length(Y)==600L)
 list(X=t(X),y=as.vector(Y))
}
for(i in seq_len(nrep)){
 d<-generate(); xc<-scale(d$X,center=TRUE,scale=FALSE); yc<-d$y-mean(d$y)
 z<-qr(xc,tol=1e-10);stopifnot(z$rank==p)
 bb<-qr.coef(z,yc); v<-rep(NA_real_,p); v[z$pivot]<-diag(chol2inv(qr.R(z)))
 full_rss<-sum(qr.resid(z,yc)^2)
 sq[,i]<-1-(full_rss+bb^2/v)/sum(yc^2)
 stopifnot(all(is.finite(sq[,i])),all(sq[,i]>0),all(sq[,i]<1))
 raw[,i]<-sqrt(sq[,i]); pear[,i]<-abs(drop(cor(d$X,d$y)))
 if(i %in% probe){
  legacy_cc<-vapply(seq_len(p),function(j)stats::cancor(d$X[,-j,drop=FALSE],d$y)$cor[1],numeric(1))
  legacy_pear<-vapply(seq_len(p),function(j)abs(stats::cor(d$X[,j],d$y)),numeric(1))
  delta[as.character(i)]<-max(abs(sq[,i]-legacy_cc^2))
  stopifnot(delta[as.character(i)]<1e-10,max(abs(pear[,i]-legacy_pear))<1e-14)
 }
 if(i%%20L==0L){cat("completed ",i,"/",nrep,"\n",sep="");flush.console()}
}
emit<-function(values,file,title,ylab){
 png(file.path(out,file),width=714,height=477,res=96,bg="white")
 par(mar=c(5,5,2,1),font.lab=2)
 boxplot(t(values),col="lightblue",lwd=1,range=0.7,main=title,xlab="Predictor index",
         ylab=ylab,whisklty=5,staplelty=2,outline=FALSE)
 dev.off()
}
emit(sq,"sis_plot.png","Distribution of Squared Sample Canonical Correlations","Squared canonical correlation")
emit(pear,"sis.png","Distribution of Absolute Pearson Correlations","Absolute Pearson Correlations")
saveRDS(list(seed=20261122L,nrep=nrep,T=n,p_z=72L,p_w=72L,r_F=42L,true_breaks=c(150L,300L,450L),
             active=c(15L,29L,44L,58L,73L:80L),canonical_raw=raw,canonical_squared=sq,abs_pearson=pear,
             verify_max_abs_squared_CCA=delta),file.path(out,"figure1_scores.rds"),version=3)
scores<-data.frame(replication=rep(seq_len(nrep),each=p),predictor_index=rep(seq_len(p),nrep),
                   canonical_raw=as.vector(raw),canonical_squared=as.vector(sq),abs_pearson=as.vector(pear))
write.csv(scores,file.path(out,"figure1_scores.csv"),row.names=FALSE)
cat("Validation max direct CCA squared discrepancies by replication:\n");print(delta)
cat("Ranges raw/squared/Pearson:\n");print(rbind(raw=range(raw),squared=range(sq),Pearson=range(pear)))
cat("lowest 12 squared-correlation median predictor IDs:\n");print(order(apply(sq,1,median))[1:12])
print(sessionInfo())


