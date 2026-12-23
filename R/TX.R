tx2<-function(dat){
rss_tx<-function(y,X){
 v<-eigen(crossprod(X),symmetric=TRUE)
 ix<-v$values>v$values[1L]*sqrt(.Machine$double.eps)
 b<-drop(crossprod(v$vectors[,ix,drop=FALSE],crossprod(X,y)))
 sum(y*y)-sum(b*b/v$values[ix])
}
n<-nrow(dat$X);p<-ncol(dat$X);epison<-max(.05,1.5*p/n)
eBIC<-function(sigma,size)
{

  eta=0
  return(n*log(sigma)+size*p*(log(n)+2*eta*log(n*p)))

}

gBIC<-function(y,X)
{
  n=length(y)
  Rss=rss_tx(y,X)
  return(log(Rss/n)+log(n)*dim(X)[2]/n)

}

cluster_point<-function(data,cluster_e)
{

  point=sort(data)
  d=rep(0,length(point)-1)
  l=1
  while(l<=(length(point)-1))
  {
    d[l]=point[l+1]-point[l]
    l=l+1
  }

  cluster_p=rep(0,length(point))
  cluster_p[1]=1
  l=2
  j=1
  while(l<=length(point))
  {
    if(d[l-1]<=n*cluster_e)
    {
      cluster_p[l]=j
    }else
    {
      j=j+1
      cluster_p[l]=j
    }
    l=l+1
  }
  result<-list(point=point,cluster_p=cluster_p)
  return(result)
}

epison_screening<-function(data){
  suppressPackageStartupMessages(library(MASS))
  y=data$y[1:n]
  X=data$X[1:n,1:(n*p)]

  ebic=rep(0,n)
  Xchoose=cbind(rep(1,n),X[,1:p])
  Rss=rss_tx(y,Xchoose)/n
  j=1
  ebic[j]=eBIC(Rss,j)
  j=j+1

  indexchoose=1
  nindexchoose=c(1:(n*epison))
  index=setdiff(c(1:n),nindexchoose)
  while(length(index)>0&(length(indexchoose)<=(n/p)))
  {
    Rss=rep(0,length(index))
    location=rep(0,length(index))
    l=1
    for (i in index)
    {
      Xnew=cbind(Xchoose,X[,(p*(i-1)+1):(p*i)])
      Rss[l]=rss_tx(y,Xnew)/n
      location[l]=i
      l=l+1
    }
    indexnew=location[which.min(Rss)]
    Xchoose=cbind(Xchoose,X[,(p*(indexnew-1)+1):(p*indexnew)])
    indexchoose=c(indexchoose,indexnew)

    ebic[j]=eBIC(min(Rss),j)
    if(j>=3)
    {
      if (ebic[j]>ebic[j-1]&ebic[j-1]>ebic[j-2])
      {
        break
      }
    }
    j=j+1

    index=index[abs(index-indexnew)>n*epison]
  }

  list(y=y,X=X,indexchoose=indexchoose)
}
agl<-function(data)
{
  suppressPackageStartupMessages(library(gglasso))
  y=data$y
  X=data$X

  index=data$indexchoose

  if(length(index)==1L)return(list(breakpoint=1L,indexscreening=index))
  Xnew=cbind(rep(1,n),X[,1:p])
  for (i in 2:length(index))
  {
    Xnew=cbind(Xnew,X[,(p*(index[i]-1)+1):(p*index[i])])
  }
  coeff=ginv(t(Xnew)%*%Xnew)%*%t(Xnew)%*%y

  coeff=coeff[2:length(coeff)]
  Xnew=Xnew[,2:dim(Xnew)[2]]

  weight=rep(0,length(index))
  for(i in 1:length(index))
  {
    weight[i]=1/sqrt(sum(coeff[(p*(i-1)+1):(p*i)]^2))
  }

  gradients=matrix(crossprod(Xnew,y-mean(y))/n,nrow=p)
  lambda_max=max(sqrt(colSums(gradients^2))/weight)
  lambda=exp(runif(50,min =log(0.0001*lambda_max), max=log(lambda_max)))
  fit2=gglasso(x=Xnew,y=y,lambda=lambda,group=rep(1:length(index),each=(dim(Xnew)[2]/length(index))),pf=weight,loss="ls")

  gbic=rep(0,50)
  if(ncol(fit2$beta)==0)stop("TX")
  gbic[]=Inf
  for(i in seq_len(ncol(fit2$beta)))
  {
    breakcoeff=fit2$beta[,i]
    breakpoint=1
    if (length(which(breakcoeff!=0))>p)
    {
      for(j in 2:(length(which(breakcoeff!=0))/p))
        breakpoint=c(breakpoint,index[which(breakcoeff!=0)[p*j]/p])
    }

    Xstar=cbind(rep(1,n),X[,1:p])

    if(length(breakpoint)>1)
    {
      for (j in 2:length(breakpoint))
      {
        Xstar=cbind(Xstar,X[,(p*(breakpoint[j]-1)+1):(p*breakpoint[j])])
      }
    }
    gbic[i]=gBIC(y,Xstar)
  }
  breakcoeff=fit2$beta[,which.min(gbic)]
  breakpoint=1
  if (length(which(breakcoeff!=0))>p)
  {
    for(j in 2:(length(which(breakcoeff!=0))/p))
      breakpoint=c(breakpoint,index[which(breakcoeff!=0)[p*j]/p])
  }
  result<-list(breakpoint=breakpoint,indexscreening=index)
  return(result)
}

BA<-function(data,aglpoint,cluster_e)
{
  y=data$y
  X=data$X
  kk=1
  point=aglpoint

  while(kk>=1)
  {
    result<-cluster_point(point,cluster_e)
    point=result$point
    cluster_p=result$cluster_p
    if(max(cluster_p)==1)
    {
      break
    }else{

      Xnew=cbind(rep(1,n),X[,1:p])
      for (l in 2:length(point))
      {
        Xnew=cbind(Xnew,X[,(p*(point[l]-1)+1):(p*point[l])])
      }
      gbic_total=gBIC(y,Xnew)

      gbic=rep(0,max(cluster_p)-1)
      for (l in 2:max(cluster_p))
      {
        indexleft=setdiff(point,c(1,point[which(cluster_p==l)]))

        Xleft=cbind(rep(1,n),X[,1:p])
        for (j in indexleft)
        {
          Xleft=cbind(Xleft,X[,(p*(j-1)+1):(p*j)])
        }
        gbic[l-1]=gBIC(y,Xleft)
      }
      if ((min(gbic)-gbic_total)<0.05)
      {
        gbic_total=min(gbic)
        point=setdiff(point,point[which(cluster_p==(which.min(gbic)+1))])
        kk=kk+1
      }else
      {
        break
      }
    }
  }

  result<-cluster_point(point,cluster_e)
  point=result$point
  cluster_p=result$cluster_p

  multi_group=setdiff(rle(cluster_p)$values[which(rle(cluster_p)$lengths>1)],1)
  single_group=setdiff(cluster_p,union(multi_group,1))

  single_final=1
  Xleft=cbind(rep(1,n),X[,1:p])
  for(l in single_group)
  {
    Xleft=cbind(Xleft,X[,(p*(point[which(cluster_p==l)]-1)+1):(p*point[which(cluster_p==l)])])
    single_final=c(single_final,point[which(cluster_p==l)])
  }

  group=NULL
  multi_final=NULL
  if(length(multi_group)>0)
  {
    group<-as.matrix(expand.grid(lapply(multi_group,function(j)point[cluster_p==j])))
    Rss<-numeric(nrow(group))
    for(l in 1:dim(group)[1])
    {
      Xleftnew=Xleft
      for(j in group[l,])
      {
        Xleftnew=cbind(Xleftnew,X[,(p*(j-1)+1):(p*j)])
      }
      Rss[l]=rss_tx(y,Xleftnew)/n
    }
    multi_final=group[which.min(Rss),]
  }

  finalpoint=union(single_final,multi_final)
  return(finalpoint)
}

 expanded<-matrix(0,n,n*p)
 for(j in seq_len(n))expanded[j:n,((j-1L)*p+1L):(j*p)]<-dat$X[j:n,,drop=FALSE]
 provided_data<-list(y=dat$y,X=expanded)
 screen<-epison_screening(provided_data)
 ag<-agl(screen)
 setdiff(BA(screen,ag$breakpoint,.05),1L)
}
