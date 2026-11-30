r06_path<-function(f,n,p){
 B<-matrix(0,n,p);intercepts<-numeric(n);pts<-c(1L,f$breaks,n+1L)
 for(k in seq_along(f$regimes)){r<-f$regimes[[k]];ix<-seq.int(pts[k],pts[k+1]-1L);if(length(r$selected))B[ix,r$selected]<-matrix(rep(r$fit$beta,each=length(ix)),nrow=length(ix));intercepts[ix]<-r$fit$intercept}
 list(path=B,intercepts=intercepts,breaks=f$breaks,screen=f$screen)
}
metrics_common<-function(d,f){
 n<-length(d$y);B<-f$path;stopifnot(identical(dim(B),dim(d$truth)),length(f$intercepts)==n,all(is.finite(B)),all(is.finite(f$intercepts)))
 br<-as.integer(f$breaks);stopifnot(identical(br,sort(unique(br))),all(br>1L&br<=n))
 S<-B!=0;tr<-d$truth!=0;u<-which(colSums(S)>0);U<-which(colSums(tr)>0);fp<-rowSums(S&!tr);fn<-rowSums(tr&!S);sz<-rowSums(S)
 hd<-if(!length(br)&&!length(d$breaks))0 else if(!length(br)||!length(d$breaks))Inf else max(c(apply(abs(outer(br,d$breaks,'-')),1,min),apply(abs(outer(br,d$breaks,'-')),2,min)))
 pc<-length(br)==length(d$breaks);cr<-NA_real_
 if(pc){pts<-c(1L,br,n+1L);tt<-c(1L,d$breaks);ss<-0;for(k in seq_len(length(pts)-1L)){sel<-which(B[pts[k],]!=0);ss<-ss+sum((B[pts[k],sel]-d$truth[tt[k],sel])^2)};cr<-sqrt(ss/length(tt))}
 c(screen_CR=if(is.null(f$screen))NA_real_ else mean(U%in%f$screen),final_SSP=as.numeric(all(U%in%u)),MSS=length(u),FP=mean(fp),FN=mean(fn),FDP=mean(fp/pmax(1,sz)),ESR=mean(rowSums(S!=tr)==0),PCE=as.numeric(pc),joint_date5=as.numeric(pc&&hd<=5),break_count=length(br),HD=hd,HD100=hd*100/n,full_MSE=mean(rowSums((B-d$truth)^2)),intercept_MSE=mean((f$intercepts-d$intercept)^2),mean_prediction_MSE=mean((f$intercepts+rowSums(d$X*B)-d$intercept-rowSums(d$X*d$truth))^2),conditional_RMSE=cr)
}
tx_cv<-function(d){
 y<-d$y;X<-d$X;n<-length(y);p<-ncol(X)
 g<-new_tx_gfrs(y,X,.1);a<-new_tx_agl(y,X,g$breaks);b<-new_tx_bea(y,X,a$breaks)
 pts<-b$fit$points;grid<-sort(10^seq(-3,3,length.out=41),decreasing=TRUE);sse<-numeric(41);cvs<-list()
 for(k in seq_len(length(pts)-1L)){
  ix<-seq.int(pts[k],pts[k+1]-1L);cv<-new_tx_alasso_cv(y[ix],X[ix,,drop=FALSE],grid,T_reference=n)
  for(j in seq_along(cv$records)){r<-cv$records[[j]];sse<-sse+colSums((y[ix[r$validation]]-r$prediction)^2)}
  cvs[[k]]<-cv
 }
 pick<-which.min(sse);lambda<-grid[pick]*sqrt(n)/log(log(n));B<-matrix(0,n,p);fits<-list()
 for(k in seq_len(length(pts)-1L)){ix<-seq.int(pts[k],pts[k+1]-1L);q<-new_tx_alasso(y[ix],X[ix,,drop=FALSE],lambda);B[ix,]<-matrix(q$coefficients[,1L],length(ix),p,byrow=TRUE);fits[[k]]<-q}
 list(path=B,intercepts=rep(0,n),breaks=b$breaks,gfrs=g,agl=a,bea=b,cv=cvs,grid=grid,loss=sse/n,selected=pick,c=grid[pick],boundary=pick%in%c(1L,41L),fits=fits)
}
lasso_kkt<-function(X,y,fit){
 beta<-as.matrix(fit$beta);res<-y-matrix(fit$a0,nrow(X),length(fit$a0),byrow=TRUE)-X%*%beta
 sc<-sqrt(colMeans(sweep(X,2,colMeans(X),'-')^2));grad<-crossprod(sweep(sweep(X,2,colMeans(X),'-'),2,sc,'/'),res)/length(y)
 pen<-matrix(fit$lambda,ncol(X),length(fit$lambda),byrow=TRUE);viol<-ifelse(beta!=0,abs(grad-pen*sign(beta)),pmax(abs(grad)-pen,0));v<-max(c(abs(colMeans(res)),viol/pmax(1,abs(grad),pen)))
 stopifnot(fit$jerr==0,v<=1e-6);v
}
slasso<-function(d){
 n<-length(d$y);fold<-ceiling(seq_len(n)/(n/10));f<-glmnet::cv.glmnet(d$X,d$y,alpha=1,standardize=TRUE,intercept=TRUE,foldid=fold,type.measure='mse',nlambda=100,parallel=FALSE,thresh=1e-16,maxit=10000000L,keep=TRUE)
 cert<-lasso_kkt(d$X,d$y,f$glmnet.fit);records<-list()
 for(k in 1:10){ix<-which(fold!=k);q<-glmnet::glmnet(d$X[ix,,drop=FALSE],d$y[ix],lambda=f$lambda,alpha=1,standardize=TRUE,intercept=TRUE,thresh=1e-16,maxit=10000000L);cert<-c(cert,lasso_kkt(d$X[ix,,drop=FALSE],d$y[ix],q));records[[k]]<-q}
 be<-as.numeric(coef(f,s='lambda.min'));list(path=matrix(be[-1],n,ncol(d$X),byrow=TRUE),intercepts=rep(be[1],n),breaks=integer(),cv=f,fold_fits=records,kkt=cert,boundary=f$lambda.min%in%range(f$lambda))
}
bp_fit<-function(d,screen,hfrac=.1){
 n<-length(d$y);X<-d$X[,screen,drop=FALSE];minimum<-max(length(screen)+2L,ceiling(hfrac*n));panel<-data.frame(y=d$y,X)
 full<-strucchange::breakpoints(y~.,data=panel,h=minimum,breaks=floor(n/minimum)-1L)
 chosen<-strucchange::breakpoints(full)$breakpoints;br<-as.integer(chosen[!is.na(chosen)]+1L);pts<-c(1L,br,n+1L);B<-matrix(0,n,ncol(d$X));inter<-numeric(n);fits<-list()
 for(k in seq_len(length(pts)-1L)){ix<-seq.int(pts[k],pts[k+1]-1L);q<-lm.fit(cbind(1,X[ix,,drop=FALSE]),d$y[ix]);stopifnot(q$rank==length(screen)+1L);B[ix,screen]<-matrix(q$coefficients[-1],length(ix),length(screen),byrow=TRUE);inter[ix]<-q$coefficients[1];fits[[k]]<-q}
 list(path=B,intercepts=inter,breaks=br,screen=screen,bic=BIC(full),fits=fits,minimum=minimum)
}
