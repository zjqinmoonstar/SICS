args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
p <- as.integer(args[1])
i <- as.integer(args[2])
stopifnot(p %in% c(160,380,390,398,402,410,450,500), i %in% 1:200)
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
out <- file.path(args[3],sprintf("ridge_%d_%03d.csv",p,i))
stopifnot(!file.exists(out))
src <- if(p<400) "dgp_below_T.R" else if(p<=410) "dgp_p402_p410.R" else sprintf("dgp_p%d.R",p)
source(file.path("appendix","c01","formal",src))
generate <- if(p<400) new_dgp1_data else new_above_data
dat <- generate(2009150200L+i,p)
j <- dat$configuration$active_stationary[2]
rows <- dat$beta[,j]!=1
dat$y[rows] <- dat$y[rows]+(.5-dat$beta[rows,j])*dat$X[rows,j]
dat$beta[rows,j] <- .5
truth <- which(colSums(dat$beta!=0)>0)
Z <- scale(dat$X,center=TRUE,scale=FALSE)
v <- dat$y-mean(dat$y)
n <- nrow(Z)
A <- crossprod(Z)/n
q <- drop(crossprod(Z,v)/n)
s <- sum(v^2)/n
a <- eigen(A,symmetric=TRUE)
b <- drop(crossprod(a$vectors,q))
V2 <- a$vectors^2
stopifnot(length(truth)==12L, n==400L, all(dat$breaks==c(133,266)))
results <- lapply(c(1e-4,.001,.01,.1,1),function(lambda){
  h <- 1/(a$values+lambda)
  g <- drop(a$vectors%*%(b*h))
  score <- (sum(b^2*h)-g^2/drop(V2%*%h))/(s+lambda)
  stopifnot(all(is.finite(score)))
  index <- order(score,seq_len(p))[1:24]
  data.frame(p=p,replication=i,lambda=lambda,CR=mean(truth %in% index))
})
write.csv(do.call(rbind,results),out,row.names=FALSE)
