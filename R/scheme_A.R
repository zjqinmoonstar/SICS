load_search<-function(){
 if(is.loaded("calc_cv"))return(invisible(NULL))
 build<-tempfile()
 dir.create(build)
 stopifnot(file.copy("R/search.cpp",build))
 cwd<-setwd(build)
 on.exit(setwd(cwd))
 target<-paste0("search",.Platform$dynlib.ext)
 cmd<-file.path(R.home("bin"),if(.Platform$OS.type=="windows")"R.exe" else "R")
 lib<-unlist(lapply(c("LAPACK_LIBS","BLAS_LIBS","FLIBS"),function(x)system2(cmd,c("CMD","config",x),stdout=TRUE)))
 status<-system2(cmd,c("CMD","SHLIB","search.cpp",lib),stdout=TRUE,stderr=TRUE)
 if(!file.exists(target))stop(paste(status,collapse="\n"))
 dyn.load(normalizePath(target))
}
new_sics <- function(y,X,d) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 stopifnot(nrow(X)==n,p<n,d>=1,d<=p,d==as.integer(d),all(is.finite(c(y,X))))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-');sc<-sqrt(colSums(xc^2))
 if(sum(yc^2)==0 || any(sc==0))stop('SICS degenerate sample')
 z<-sweep(xc,2,sc,'/');s<-svd(z)
 if(min(s$d)<=max(n,p)*.Machine$double.eps*max(s$d))stop('SICS rank failure')
 b<-drop(s$v%*%(crossprod(s$u,yc)/s$d));iv<-rowSums(sweep(s$v,2,s$d,'/')^2)
 gain<-b^2/iv;rss<-sum((yc-z%*%b)^2)
 list(selected=order(-gain,seq_len(p)),cc=1-(rss+gain)/sum(yc^2))
}

fold30<-function(n,w){
 id<-((seq_len(n)-1L)%/%w)%%5L
 lapply(0:4,function(k){v<-which(id==k);list(train=setdiff(seq_len(n),v),validation=v)})
}

rank30<-function(y,X){
 n<-length(y);p<-ncol(X);ds<-seq.int(ceiling(2.5*log(n)),floor(5*log(n)))
 stopifnot(max(ds)<p)
 orderat<-function(i)new_sics(y[i],X[i,,drop=FALSE],p)$selected
 scores<-sapply(c(1L,5L,10L),function(w){
  a<-which(((seq_len(n)-1L)%/%w)%%2L==0L);b<-setdiff(seq_len(n),a)
  x<-orderat(a);v<-orderat(b)
  common<-cumsum(tabulate(pmax(match(seq_len(p),x),match(seq_len(p),v)),p))[ds]
  (common-ds*ds/p)/(ds-ds*ds/p)
 })
 d<-ds[order(-rowMeans(scores),ds)[1L]]
 sort(orderat(seq_len(n))[seq_len(d)])
}
screen_job<-function(da,sup=NULL){
 y<-da$y;X<-da$X;n<-length(y)
 fs<-c(fold30(n,5L),fold30(n,10L),list(list(train=seq_len(n))))
 cols<-lapply(fs,function(f)if(is.null(sup))rank30(y[f$train],X[f$train,,drop=FALSE])else sup)
 list(cols=cols)
}
gridset<-function(t,ds,n,lens,grids){
 A<-sort(unique(unlist(lapply(grids,"[[","A"))));C<-sort(unique(unlist(lapply(grids,"[[","C"))))
 B<-sort(unique(unlist(lapply(grids,"[[","B"))));E<-sort(unique(unlist(lapply(grids,"[[","E"))))
 h<-floor(outer(A,lens^.2,'*'))
 ok<-if(t=="20a")2*h else h
 A<-A[rowSums(sweep(ok,2,ds+1,">") & sweep(2*h,2,lens,"<="))==length(ds)]
 if(!length(A))stop('illegal grid')

  ii<-lapply(grids,function(g){
    x<-which(A%in%g$A)
    if(!length(x))return(integer())
    x<-as.vector(outer(x,(which(C%in%g$C)-1L)*length(A),'+'))
    x<-as.vector(outer(x,(which(B%in%g$B)-1L)*length(A)*length(C),'+'))
    as.integer(outer(x,(which(E%in%g$E)-1L)*length(A)*length(C)*length(B),'+'))
  })
  ix<-as.integer(unlist(ii));actual<-sort(unique(ix))
  aa<-actual-1L;gg<-aa%/%length(A);bb<-gg%/%length(C)
  grid<-data.frame(ah=A[1L+aa%%length(A)],Ch=C[1L+gg%%length(C)],a1=B[1L+bb%%length(B)],eta=E[1L+bb%/%length(B)])
  val<-list(A=A,C=C,B=B,E=E,actual=actual,shape=as.integer(c(length(A),length(C),length(B),length(E))),grid=grid,indices=match(ix,actual),ends=as.integer(cumsum(lengths(ii))))
 val
}
runpath<-function(da,cols,tab,grids,rule=0L){
 n<-length(da$y);fs<-c(fold30(n,5L),fold30(n,10L),list(list(train=seq_len(n),validation=integer())))
 lens<-vapply(fs,function(f)length(f$train),integer(1));ds<-lengths(cols)
 v<-gridset(tab,ds,n,lens,grids)
 scale<-if(tab=='15n')var(da$y)else 1
 ng<-nrow(v$grid);N<-length(grids)
 fold<-function(f,idx=integer(0)){
   k<-if(f==11)as.integer(floor(.5*log(n)^1.5))else min(10L,as.integer(floor(log(lens[f])^1.5)))
   ff<-fs[[f]]
   h<-as.integer(floor(v$A*lens[f]^.2))
   .C("calc_cv",as.double(da$y),as.double(da$X[,cols[[f]],drop=FALSE]),n,as.integer(ds[f]),as.integer(ff$train),as.integer(lens[f]),as.integer(ff$validation),length(ff$validation),h,as.integer(round(v$C*10)),as.double(v$B),as.double(v$E),as.integer(c(v$shape,k,rule)),as.double(scale),as.integer(idx),length(idx),v$actual,as.integer(ng),loss=double(ng),Q=integer(ng),bp=integer(14L*length(idx)))
 }
 L<-matrix(0,ng,10L);Q<-matrix(0L,ng,10L)
 for(f in 1:10){u<-fold(f);L[,f]<-u$loss;Q[,f]<-u$Q}
 sel<-.C('select_cv',as.double(L),as.integer(Q),v$shape,v$indices,v$ends,N,v$actual,as.integer(ng),ids=integer(N),min=double(N),avg=double(N),meanq=double(N),NAOK=TRUE)
 if(any(sel$ids==0L))stop("CV")
 b<-matrix(fold(11L,sel$ids)$bp,ncol=14L,byrow=TRUE)
 invalid<-sel$ids==0L|b[,1]<0L
 b[invalid,1]<--1L
 if(any(invalid))stop("CV")
 g<-v$grid[pmax(1L,sel$ids),,drop=FALSE]
 list(breaks=as.integer(b[1,4L+seq_len(b[1,1])]),q=b[1,2],h=b[1,4],screen=cols[[11L]],params=g)
}
ic2.path<-function(y,x,grid,norm=FALSE){
 n<-length(y);p<-ncol(x)

 pen<-grid*sqrt(n)*if(norm)var(y) else 1
 meanx<-colMeans(x);meany<-mean(y)
 xc<-sweep(x,2,meanx);s<-sqrt(colSums(xc^2))
 z<-sweep(xc,2,s,"/");zy<-crossprod(z,y-meany);gram<-crossprod(z)
 keep<-seq_len(p);coef<-matrix(0,p+1L,length(grid));remain<-seq_along(grid)
 while(length(remain)){
  if(length(keep)>=n){
   rss<-vapply(seq_along(keep),function(j)sum(lm.fit(cbind(1,x[,keep[-j],drop=FALSE]),y)$residuals^2),numeric(1))
   keep<-keep[-which.min(rss)]
   next
  }
  if(!length(keep)){coef[1,remain]<-meany;break}
  iv<-chol2inv(chol(gram[keep,keep,drop=FALSE]))
  b<-drop(iv%*%zy[keep]);gain<-b*b/diag(iv);j<-which.min(gain)
  done<-remain[pen[remain]<gain[j]]
  if(length(done)){
   v<-b/s[keep]
   coef[1,done]<-meany-sum(meanx[keep]*v)
   coef[keep+1L,done]<-v
   remain<-setdiff(remain,done)
  }
  keep<-keep[-j]
 }
 coef
}
ic2.regime<-function(y,x,norm=FALSE,grid=(35:46)/20){
 n<-length(y);fold<-(seq_len(n)-1L)%%5L
 loss<-vapply(0:4,function(k){
  tr<-fold!=k
  fit<-ic2.path(y[tr],x[tr,,drop=FALSE],grid,norm)
  colMeans((y[!tr]-cbind(1,x[!tr,,drop=FALSE])%*%fit)^2)
 },numeric(length(grid)))
 a<-grid[order(rowMeans(loss^2),rowMeans(loss),grid)[1L]]
 list(a2=a,coef=drop(ic2.path(y,x,a,norm)))
}
ic2.fit<-function(y,X,sel,bp,norm=FALSE){
 pts<-c(1L,sort(bp),length(y)+1L)
 b<-matrix(0,length(y),ncol(X));a<-v<-numeric(length(y))
 for(k in seq_len(length(pts)-1L)){
  i<-seq.int(pts[k],pts[k+1L]-1L)
  f<-ic2.regime(y[i],X[i,sel,drop=FALSE],norm)
  b[i,sel]<-rep(f$coef[-1L],each=length(i));a[i]<-f$coef[1L];v[i]<-f$a2
 }
 list(beta=b,intercept=a,a2=v[pts[-length(pts)]])
}
support.stats<-function(truth,beta){
 u<-truth!=0;v<-beta!=0;g<-colSums(v)>0;fp<-rowSums(v&!u)
 c(SSP=100*all(g[colSums(u)>0]),MSS=sum(g),FP=mean(fp),FDP=100*mean(fp/pmax(1,rowSums(v))),ESR=100*mean(rowSums(u!=v)==0),MSE=mean(rowSums((truth-beta)^2)))
}
fit_A<-function(da,tab=1,sup=NULL,rule=0L,estimate=TRUE){
 load_search()
 grids<-list(list(A=seq(7,13,.5),C=c(1.2,1.7),B=seq(2,27,2.5),E=if(rule==2L).71 else (71:80)/100))
 sc<-screen_job(da,sup)
 f<-runpath(da,sc$cols,tab,grids,rule)
 if(estimate)f<-c(f,ic2.fit(da$y,da$X,f$screen,f$breaks,tab=="15n"))
 f
}
refine<-function(d,f){
 f$actual<-list(h=f$h)
 f$objective_screen<-which(colSums(f$beta!=0)>0)
 f$breaks<-m14_refine(d$y,d$X,f)$breaks
 b<-ic2.fit(d$y,d$X,f$screen,f$breaks)
 f[names(b)]<-b
 f
}
criteria<-function(d,f){
 y<-d$y;T<-length(y);b<-d$breaks;u<-f$breaks
 ok<-length(b)==length(u)
 hd<-if(length(b)&&length(u)){
  z<-abs(outer(b,u,'-'))
  max(apply(z,1,min),apply(z,2,min))*100/T
 }else NA_real_
 a<-c(CR=100*mean(d$support%in%f$screen),FPCE=100*(f$q==length(b)),PCE=100*ok,HD=hd,Zero=100*(!length(u)))
 if(is.null(f$beta))return(a)
 loss<-if(ok)mean(rowSums((f$beta[c(1L,u),,drop=FALSE]-d$truth[c(1L,b),,drop=FALSE])^2))else NA_real_
 c(a,RMSE=loss,SCR=100*mean(rowSums(f$beta!=0 & d$truth!=0)/pmax(1,rowSums(d$truth!=0))),support.stats(d$truth,f$beta))
}
measure_A<-function(da){
 invisible(gc(FALSE))
 if(file.access("/proc/self/clear_refs",2L)==0)cat("5\n",file="/proc/self/clear_refs")
 start<-proc.time()
 f<-fit_A(da)
 elapsed<-unname((proc.time()-start)[3L])
 peak<-if(file.exists("/proc/self/status")){
  a<-grep("^VmHWM:",readLines("/proc/self/status"),value=TRUE)
  as.numeric(strsplit(trimws(a),"[[:space:]]+")[[1]][2L])/1024
 }else if(.Platform$OS.type=="windows"){
  as.numeric(system2("powershell",c("-NoProfile","-Command",shQuote(sprintf("(Get-Process -Id %d).PeakWorkingSet64",Sys.getpid()))),stdout=TRUE))/2^20
 }else as.numeric(system2("ps",c("-o","rss=","-p",Sys.getpid()),stdout=TRUE))/1024
 c(criteria(da,f),Runtime=elapsed,Memory=peak)
}
summarize<-function(x){
 y<-do.call(rbind,x)
 M<-apply(y,2,function(z)if(any(is.finite(z)))mean(z[is.finite(z)])else NA_real_)
 S<-apply(y,2,function(z){v<-z[is.finite(z)];if(length(v)>1L)sd(v)/sqrt(length(v))else NA_real_})
 for(nm in intersect(c('MSE','RMSE'),names(M))){
  M[nm]<-sqrt(M[nm]);S[nm]<-if(is.finite(M[nm])&&M[nm]>0)S[nm]/(2*M[nm])else NA_real_
 }
 names(M)[names(M)=='MSE']<-'URMSE'
 data.frame(criterion=names(M),mean=unname(M),SE=unname(S),n=unname(colSums(is.finite(y))))
}
