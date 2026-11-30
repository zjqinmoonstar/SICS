library(MASS)
library(tseries)
library(psych)
library(pracma)
library(tidyverse)
library(tcltk)
library(ggplot2)
library(gglasso)
library(scales)
library(glmnet)
###############################################################
tcode <- T

data <- t(na.omit(t(read.csv('current.csv'))))[,-1]

if (tcode){
  data <- t(na.omit(t(read.csv('fred_md_tcode_mod.csv'))))[,-1]
}

y_pre <- data[,ncol(data)]
y_pre <- as.numeric(y_pre)

# X
X <- data[,-ncol(data)]
X <- apply(X, c(1,2), as.numeric)
X <- t(X)
r <- nrow(X)
Y <- y_pre

# Y
X.copy <- X
Y.copy <- Y
radius <- 20
num_samples <- length(Y)
tuxie <- T

p1 <- 330:557
p2 <- 558:690
#p3 <- 330:690
p.list <- list(p1,p2)#,p3)

############################################################## Functions

BIC <- function(sigma, Q, n){
  return(sigma + Q * lambda_b / sqrt(n))
}

breve_S.sics <- function(S,n){
  Shat <- c()
  breve_radius <- ceiling(1.25*h_T)
  for (t in c(S,n)){
    Shat <- union(Shat, seq((t - breve_radius), (t + breve_radius), 1))
  }
  Shat <- Shat[which(Shat > 0)]
  Shat <- Shat[which(Shat <= n)]
  return(Shat)
}

reg_beta <- function(Xd,Yd){
  Xd.rowmean <- rowMeans(Xd)
  for (i in 1:dim(Xd)[2]){
    Xd[,i] <- Xd[,i] - Xd.rowmean
  }
  Yd <- Yd - mean(Yd)
  return(ginv(Xd %*% t(Xd)) %*% Xd %*% Yd)
}

reg_sigma <- function(Xd,Yd){
  Xd.rowmean <- rowMeans(Xd)
  Yd.mean <- mean(Yd)
  for (i in 1:dim(Xd)[2]){
    Xd[,i] <- Xd[,i] - Xd.rowmean
  }
  Yd <- Yd - mean(Yd)
  return((1/length(Yd)) * (
    sum(Yd^2) - Yd %*% (t(Xd) %*% reg_beta(Xd, Yd))
  )
  )
} 

breve_S <- function(S){
  Shat <- c()
  if (tuxie == T){breve_radius <- floor(eps_tx * num_samples)} else {breve_radius <- ceiling(1.25*h_T)}
  for (t in c(S,num_samples)){
    Shat <- union(Shat, seq((t - breve_radius), (t + breve_radius), 1))
  }
  Shat <- Shat[which(Shat > 0)]
  Shat <- Shat[which(Shat <= num_samples)]
  return(Shat)
}

alasso <- function(X,Y){
  ols_coef <- reg_beta(X, Y)[,1]
  X <- t(X)
  
  adaptive_model <- cv.glmnet(
    X,                    
    Y,                    
    penalty.factor = 1 / abs(ols_coef)^2, 
    intercept=F,
    nfolds = 5
  )
  best_lambda <- adaptive_model$lambda.min
  coefficient_estimates <- coef(adaptive_model, s = "lambda.min")
  final_coef <- as.vector(coefficient_estimates)
  names(final_coef) <- rownames(coefficient_estimates)
  return(final_coef)
}

eBIC <- function(sigma, size, p_ebic)
{
  eta=1-log(num_samples)/(3*log(num_samples*p_ebic))
  return(num_samples*log(sigma)+size*p_ebic*(log(num_samples)+2*eta*log(num_samples*p_ebic)))
}
gBIC<-function(y,X)
{
  n=length(y)
  Rss=t(y)%*%(diag(n)-X%*%ginv(t(X)%*%X)%*%t(X))%*%y
  return(log(Rss/n)+log(n)*dim(X)[2]/n)
  #return(log(Rss/n)+0.2*log(n)*dim(X)[2]/n)
}

compare_beta <- function(b1,b2){
  p_b1 <- length(b1)
  res <- 0
  if (p_b1 == length(b2)){
    for (i in 1:p_b1){
      if (b1[i] != 0){
        if (b2[i] != 0){
          res <- res + 1
        }
      }
    }
  }
  return(res)
}

foldid_vec = function(TT, k) {
  
  seq.interval = split(1:TT, ceiling(seq_along(1:TT)/(TT/k)))
  
  id = rep(0, TT)
  for (j in 1:k) {
    id[seq.interval[[j]]] = j
  }
  
  return(id)
}

meishi <- function(Y,X,p_or_s){
  Y.Train.Las = Y
  X.Train.Las = t(X)
  
  out.Las <- cv.glmnet(X.Train.Las,Y.Train.Las,foldid = foldid_vec(nrow(X.Train.Las), 10), intercept = F, 
                       standardize = p_or_s ,penalty.factor = rep(1,ncol(X.Train.Las)), )
  coef.Las <- as.vector(coef(out.Las, s = out.Las$lambda.min))
  return(coef.Las)
}