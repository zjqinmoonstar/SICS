.libPaths(c(normalizePath('library'),.libPaths()))
library(digest);library(jsonlite)
root<-getwd();oldroot<-'/root/autodl-tmp/Major17/r06_round05_20261025_1140'
setwd('r06');source('loader.R');setwd(root)
load_functions('source/comparators.R',c('new_tx_ols','new_tx_segments','new_tx_ic','new_tx_gfrs','new_tx_design','new_tx_bea','new_tx_agl','new_tx_alasso','new_tx_lasso_polish','new_tx_alasso_cv','new_fusion_path','new_fusion_polish','new_fusion_at','new_fusion_pipeline'))
load_functions('source/fusion_verify.R','new_m17_tolerance_verify_fit')
change_body<-function(f,a,b){s<-paste(deparse(f,width.cutoff=500L),collapse='\n');stopifnot(grepl(a,s,fixed=TRUE));eval(parse(text=gsub(a,b,s,fixed=TRUE)))}
new_tx_agl<-change_body(new_tx_agl,'maxit = 1000000L','maxit = 10000000L')
new_fusion_path<-change_body(new_fusion_path,'max_iter = 300L','max_iter = 1000L')
new_fusion_polish<-change_body(new_fusion_polish,'decomposition <- svd(face_x, nu = 0L, nv = length(face))','decomposition <- qr(t(face_x), tol = 1e-12, LAPACK = FALSE)')
new_fusion_polish<-change_body(new_fusion_polish,'rank <- sum(decomposition$d > 1e-12 * max(decomposition$d))','rank <- decomposition$rank')
new_fusion_polish<-change_body(new_fusion_polish,'direction <- decomposition$v[, rank + 1L]','direction <- qr.Q(decomposition, complete = TRUE)[, rank + 1L]')
base_polish<-new_fusion_polish
new_fusion_polish<-function(y,X,beta,lambda,kkt_tolerance=1e-6,max_sweeps=200L)base_polish(y,X,beta,lambda,kkt_tolerance=1e-6,max_sweeps=5000L)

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
 g<-new_tx_gfrs(y,X,.05);a<-new_tx_agl(y,X,g$breaks);b<-new_tx_bea(y,X,a$breaks)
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
bp_fit<-function(d,screen){
 n<-length(d$y);X<-d$X[,screen,drop=FALSE];minimum<-max(length(screen)+2L,ceiling(.1*n));panel<-data.frame(y=d$y,X)
 full<-strucchange::breakpoints(y~.,data=panel,h=minimum,breaks=floor(n/minimum)-1L)
 chosen<-strucchange::breakpoints(full)$breakpoints;br<-as.integer(chosen[!is.na(chosen)]+1L);pts<-c(1L,br,n+1L);B<-matrix(0,n,ncol(d$X));inter<-numeric(n);fits<-list()
 for(k in seq_len(length(pts)-1L)){ix<-seq.int(pts[k],pts[k+1]-1L);q<-lm.fit(cbind(1,X[ix,,drop=FALSE]),d$y[ix]);stopifnot(q$rank==length(screen)+1L);B[ix,screen]<-matrix(q$coefficients[-1],length(ix),length(screen),byrow=TRUE);inter[ix]<-q$coefficients[1];fits[[k]]<-q}
 list(path=B,intercepts=inter,breaks=br,screen=screen,bic=BIC(full),fits=fits,minimum=minimum)
}
dp_fit<-function(d){
 load_functions('source/dp_core.R',c('new_m17_dp_segment','new_m17_dp_costs','new_m17_dp_partition'))
 load_functions('source/dp_cv.R','new_m17_dp_cv');load_functions('source/dp_adaptive.R','new_m17_dp_adaptive')
 Rcpp::sourceCpp('source/dp.cpp',cacheDir='build',rebuild=FALSE,showOutput=FALSE)
 Rcpp::sourceCpp('source/dp_warm.cpp',cacheDir='build',rebuild=FALSE,showOutput=FALSE)
 new_m17_dp_segment<<-dp_segment_v2
 original_cost<-new_m17_dp_costs;cache<-new.env(parent=emptyenv())
 new_m17_dp_costs<<-function(y,X,lambda,min_length=1L,...){key<-paste(length(y),format(lambda,digits=17),min_length,sep='_');if(!exists(key,cache,inherits=FALSE))assign(key,original_cost(y,X,lambda,min_length,...),cache);get(key,cache,inherits=FALSE)}
 q<-new_m17_dp_adaptive(d$y,d$X,globalenv(),min_length=max(ncol(d$X)+2L,ceiling(.1*length(d$y))))
 for(k in seq_along(q$final$fits)){z<-q$final$fits[[k]];ix<-seq.int(q$final$partition$starts[k],q$final$partition$ends[k]);g<--2*crossprod(d$X[ix,,drop=FALSE],d$y[ix]-d$X[ix,,drop=FALSE]%*%z$beta);v<-max(ifelse(z$beta==0,pmax(abs(g)-z$penalty,0),abs(g+z$penalty*sign(z$beta))));stopifnot(v<=z$kkt_bound*1.001)}
 list(path=q$final$beta,intercepts=rep(0,length(d$y)),breaks=q$final$partition$breaks,selection=q,boundary=q$boundary_unresolved)
}

dp_segment_v2<-function(y,X,lambda,full_n=nrow(X),kkt_tolerance=1e-8,max_sweeps=100000L){
  first<-tryCatch(new_m17_dp_segment_cpp(as.numeric(y),as.matrix(X),lambda,as.integer(full_n),kkt_tolerance,as.integer(max_sweeps)),error=function(e)e)
  if(!inherits(first,'error'))return(first)
  if(!grepl('failed KKT gate',conditionMessage(first),fixed=TRUE))stop(first)
  m<-length(y);pen<-lambda*sqrt(max(m,log(max(full_n,ncol(X)))))
  fit<-glmnet::glmnet(X,y,alpha=1,lambda=pen/(2*m),standardize=FALSE,intercept=FALSE,thresh=1e-16,maxit=10000000L)
  beta<-as.numeric(fit$beta);res<-as.numeric(y-X%*%beta);grad<--2*as.numeric(crossprod(X,res));bound<-kkt_tolerance*max(1,pen,2*max(abs(crossprod(X,y))))
  violation<-max(ifelse(beta==0,pmax(abs(grad)-pen,0),abs(grad+pen*sign(beta))))
  if(fit$jerr!=0||violation>bound){
   polished<-tryCatch(new_tx_lasso_polish(y,X,rep(1,ncol(X)),pen,beta,kkt_tolerance=1e-8,max_sweeps=10000L),error=function(e)e)
   if(!inherits(polished,'error')){
    beta<-polished$beta;res<-as.numeric(y-X%*%beta);grad<--2*as.numeric(crossprod(X,res));violation<-max(ifelse(beta==0,pmax(abs(grad)-pen,0),abs(grad+pen*sign(beta))))
    if(violation<=bound)return(list(beta=beta,rss=sum(res^2),objective=sum(res^2)+pen*sum(abs(beta)),penalty=pen,kkt=violation,kkt_bound=bound,sweeps=polished$sweeps,intercept=0,standardize=FALSE,observations=m,solver='same-objective active-face polish after glmnet',initial_solver_error=conditionMessage(first)))
   }
   warm<-new_m17_dp_segment_warm_cpp(as.numeric(y),as.matrix(X),beta,lambda,as.integer(full_n),kkt_tolerance,as.integer(max_sweeps));warm$solver<-'same-objective CD warm start from glmnet';warm$initial_solver_error<-conditionMessage(first);return(warm)
  }
  list(beta=beta,rss=sum(res^2),objective=sum(res^2)+pen*sum(abs(beta)),penalty=pen,kkt=violation,kkt_bound=bound,sweeps=NA_integer_,intercept=0,standardize=FALSE,observations=m,solver='glmnet raw-X same-objective fallback',initial_solver_error=conditionMessage(first))
 }
