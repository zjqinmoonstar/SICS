blockdev_loss <- function(X,Y,tolerance=1e-10) {
  xc <- sweep(X,2,colMeans(X),"-")
  scales <- sqrt(colSums(xc^2));stopifnot(all(scales>.Machine$double.eps))
  xs <- sweep(xc,2,scales,"/")
  sv <- svd(xs,nu=ncol(X),nv=ncol(X))
  stopifnot(min(sv$d)>tolerance*max(sv$d))
  yc <- sweep(Y,2,colMeans(Y),"-"); tss <- colSums(yc^2)
  b <- sv$v%*%sweep(crossprod(sv$u,yc),1,sv$d,"/")
  invdiag <- rowSums(sweep(sv$v,2,sv$d,"/")^2)
  sweep(sweep(b^2,1,invdiag,"/"),2,tss,"/")
}
blockdev2_rule <- list(width=160L,step=20L,k=4L)
blockdev2_grid <- function(rule=blockdev2_rule)
  cbind(start=seq.int(1L,401L-rule$width,by=rule$step),width=rule$width)
blockdev2_scores <- function(data) {
  X <- data[[1L]]$X; Y <- do.call(cbind,lapply(data,function(d)d$y))
  grid <- blockdev2_grid()
  arr <- simplify2array(lapply(seq_len(nrow(grid)),function(j) {
    at <- grid[j,"start"]+seq_len(grid[j,"width"])-1L
    blockdev_loss(X[at,,drop=FALSE],Y[at,,drop=FALSE])
  }))
  list(pooled=blockdev_loss(X,Y),
       block=apply(arr,c(1,2),function(x)mean(sort(x,decreasing=TRUE)[1:4])))
}
ridge9<-function(g){
 p<-c(160L,380L,390L,398L,402L,410L,450L,500L)[g]
 d<-sics_generate(sics_config(pz=p%/%2L,pw=p%/%2L,rF=30L),odd=-.5)
 truth<-d$support
 coverage<-function(x)100*mean(truth%in%head(order(x),24))
 orig<-if(p<400L)100*mean(truth%in%head(new_sics(d$y,d$X,p)$selected,24L))else NA_real_
 Z<-scale(d$X)
 y<-drop(scale(d$y))
 K<-tcrossprod(Z)/399
 gv<-vapply(seq_len(p),function(j){
  e<-eigen(K-tcrossprod(Z[,j])/399,symmetric=TRUE)
  ix<-e$values>max(e$values)*sqrt(.Machine$double.eps)
  sum(crossprod(e$vectors[,ix,drop=FALSE],y)^2)/399
 },numeric(1))
 z<-scale(d$X,scale=FALSE)
 bR<-d$truth
 bR[,truth[2]]<-abs(bR[,truth[2]])
 v<-rowSums(d$X*bR)+d$noise
 v<-v-mean(v)
 a<-eigen(crossprod(z)/400,symmetric=TRUE)
 b<-drop(crossprod(a$vectors,crossprod(z,v)/400))
 V<-a$vectors^2
 lambdas<-c(1e-4,.001,.01,.1,1)
 rates<-vapply(lambdas,function(lambda){
  h<-1/(a$values+lambda)
  u<-drop(a$vectors%*%(b*h))
  coverage((sum(b^2*h)-u^2/drop(V%*%h))/(mean(v^2)+lambda))
 },numeric(1))
 c(SICS=orig,Generalized=coverage(gv),setNames(rates,paste0('Ridge_',lambdas)))
}
blocks<-function(){
 a<-sics_generate(sics_config(pz=40L,pw=40L),odd=-.5)
 X<-a$X;noise<-a$y-rowSums(a$truth*X)
 response<-function(br,s){
  B<-a$truth[c(1,167,334),]
  b<-B[findInterval(1:400,br)+1L,];b[,9]<-s
  noise+rowSums(b*X)
 }
 b<-response(201L,rep(c(1,-1),each=200))
 c1<-response(c(161L,241L),1.1*(1:400>160 & 1:400<=240))
 scores<-blockdev2_scores(list(list(X=X,y=a$y),list(y=b),list(y=c1)))
 unlist(lapply(scores,function(mat)apply(mat,2,function(x)100*(9L%in%head(order(-x),16L)))))
}
correlation<-function(g){
 rho<-c(0,.5,.9,.95)[g]
 one<-function(r,s){
  d<-sics_generate(sics_config(T=500L,pz=40L,pw=40L),odd=-.5,rho=r)
  if(s>0)d$X[,1]<-s*d$X[,9]+sqrt(1-s*s)*sd(d$X[,9])*rnorm(500)
  100*(9L%in%head(new_sics(d$y,d$X,80)$selected,18L))
 }
 c(Background=one(rho,0),Surrogate=one(0,rho))
}
benchmark<-function(B=200L){
 mean(replicate(B,{
  d<-sics_generate(sics_config(pz=45L,pw=45L,rF=30L),odd=-.5)
  system.time(vapply(1:90,function(j)cancor(d$X[,-j],matrix(d$y,ncol=1))$cor[1]^2,numeric(1)))[["elapsed"]]
 }))
}
python_command<-local({
 cache<-new.env(parent=emptyenv())
 function(packages){
  override<-Sys.getenv("PYTHON")
  key<-paste(c(override,Sys.getenv("PATH"),packages),collapse="|")
  if(!is.null(cache[[key]]))return(cache[[key]])
  candidates<-if(nzchar(override))override else c("python","python3")
  paths<-unique(unname(Sys.which(candidates)))
  paths<-paths[nzchar(paths)]
  if(!length(paths))stop("Python 3 not found. Set PYTHON to its executable.",call.=FALSE)
  probe<-paste0("import sys; assert sys.version_info.major == 3; import ",paste(packages,collapse=","))
  for(exe in paths){
   status<-tryCatch(system2(exe,c("-B","-c",shQuote(probe)),stdout=FALSE,stderr=FALSE),error=function(e)1L)
   if(isTRUE(status==0L)){
    cache[[key]]<-exe
    return(exe)
   }
  }
  stop("Check PYTHON and run ",shQuote(paths[1])," -m pip install ",paste(packages,collapse=" "),call.=FALSE)
 }
})

check_packages<-function(tables){
 needs<-list(MASS=c(2,4,5),gglasso=c(2,4,5,18),glmnet=c(3,4,5,18,19),
             jsonlite=c(4,5,17,18),digest=c(4,5),strucchange=18,Rcpp=18,RcppArmadillo=18)
 required<-names(needs)[vapply(needs,function(x)any(tables%in%x),logical(1))]
 missing<-required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
 if(length(missing))stop("Missing R packages. Run install.packages(c(",
                         paste(shQuote(missing,type="sh"),collapse=", "),")) in R.",call.=FALSE)
 if(18%in%tables)python_command("numpy")
 invisible(NULL)
}

run_empirical<-function(args=character()){
 modules<-c("numpy","pandas")
 if(!identical(args,"panel"))modules<-c(modules,"scipy")
 if(identical(args,"--check"))modules<-c(modules,"matplotlib")
 python<-python_command(modules)
 prev<-Sys.getenv("RSCRIPT",unset=NA_character_)
 if(is.na(prev)||!nzchar(prev)){
  on.exit(if(is.na(prev))Sys.unsetenv("RSCRIPT") else Sys.setenv(RSCRIPT=prev))
  Sys.setenv(RSCRIPT=file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript"))
 }
 status<-system2(python,c("-B","empirical/run_tables45.py",args))
 if(status!=0L)stop("Python exited with status ",status,call.=FALSE)
 invisible(NULL)
}

aux_table<-function(table,cell,R){
 if(table%in%6:8){
  run_empirical("panel")
  return(invisible(NULL))
 }
 groups<-if(cell==0L)seq_len(c(8L,1L,4L)[table-8L])else cell
 do.call(rbind,lapply(groups,function(g){
  z<-lapply(seq_len(R),function(i)switch(table-8L,ridge9(g),blocks(),correlation(g)))
  data.frame(table=table,cell=g,summarize(z))
 }))
}
