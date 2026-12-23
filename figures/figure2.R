if(!interactive()&&dev.cur()==1L)pdf(NULL)
library(MASS)
new_ols <- function(y,X) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 if(nrow(X)!=n || n<=p+1L || any(!is.finite(c(y,X))))return(list(ok=FALSE,rss=Inf,reason='sample'))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-')
 if(!p)return(list(ok=TRUE,rss=sum(yc^2),beta=numeric(),intercept=mean(y)))
 sc<-sqrt(colSums(xc^2));if(any(sc==0))return(list(ok=FALSE,rss=Inf,reason='rank'))
 z<-sweep(xc,2,sc,'/');q<-qr(z,tol=max(n,p)*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<p)return(list(ok=FALSE,rss=Inf,reason='rank'))
 b<-drop(qr.coef(q,yc))/sc
 list(ok=TRUE,rss=sum(qr.resid(q,yc)^2),beta=b,intercept=mean(y)-sum(colMeans(X)*b))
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
 list(selected=sort(order(-gain,seq_len(p))[seq_len(d)]),cc=1-(rss+gain)/sum(yc^2))
}

new_segment_rss <- function(y,X,breaks) {
 pts<-c(1L,sort(breaks),length(y)+1L)
 sum(vapply(seq_len(length(pts)-1L),function(i){ix<-seq.int(pts[i],pts[i+1L]-1L);new_ols(y[ix],X[ix,,drop=FALSE])$rss},numeric(1)))
}

lrs_select_scores <- function(centers, scores, h, M) {
  stopifnot(length(centers)==length(scores), length(h)==1L, h>=1L,
            h==as.integer(h), M>=1L, M==as.integer(M),
            !anyDuplicated(centers), all(is.finite(scores)))
  o<-order(centers); centers<-as.integer(centers[o]);scores<-scores[o]
  chosen<-integer(); available<-rep(TRUE,length(centers))
  for(k in seq_len(M)) {
    ix<-which(available)
    if(!length(ix))return(list(ok=FALSE,reason='budget_exhausted',order=chosen,
                               requested=M,achieved=length(chosen)))

    j<-ix[which.max(scores[ix])]; b<-centers[j]; chosen<-c(chosen,b)
    available[abs(centers-b)<h]<-FALSE
  }
  list(ok=TRUE,breaks=sort(chosen),order=chosen,requested=M,achieved=M)
}

lrs_candidates <- function(y,X,h,M) {
  X<-as.matrix(X); n<-length(y); p<-ncol(X)
  stopifnot(nrow(X)==n,all(is.finite(y)),all(is.finite(X)),
            h>=1L,h==as.integer(h),M>=1L,M==as.integer(M))
  if(2*h>n || 2*h<=p+1L)return(list(ok=FALSE,reason='local_sample_size'))
  centers<-seq.int(h+1L,n+1L-h);scores<-numeric(length(centers))
  for(j in seq_along(centers)) {
    b<-centers[j]; ix<-seq.int(b-h,b+h-1L)
    z<-cbind(1,X[ix,,drop=FALSE]); norms<-sqrt(colSums(z^2))
    if(any(norms==0))return(list(ok=FALSE,reason='local_rank',center=b))

    z<-sweep(z,2,norms,'/'); tol<-max(dim(z))*.Machine$double.eps
    q<-qr(z,tol=tol,LAPACK=FALSE)
    if(q$rank<ncol(z))return(list(ok=FALSE,reason='local_rank',center=b))
    scores[j]<-sum(qr.resid(q,y[ix])^2)
  }
  ans<-lrs_select_scores(centers,scores,h,M)
  ans$centers<-centers;ans$scores<-scores;ans
}

num_samples<-600L;j_p<-4L;r_F<-42L;break_dis<-5L;d<-21L;h<-24L;Ch<-2;rho<-sqrt(600);eta<-.6
generate<-function(){

    p_z <- ceiling(j_p*(num_samples)^0.45)
    p_w <- ceiling(j_p*(num_samples)^0.45)
    p <- p_w + p_z
    p_z_copy <- p_z
    p_w_copy <- p_w

    inno_dim <- 1+p_z+r_F+p_w
    mean_vector <- rep(0, inno_dim)
    cov_matrix <- 2*diag(inno_dim)
    random_samples <- mvrnorm(num_samples, mu = mean_vector, Sigma = cov_matrix)
    u <- random_samples[,1]
    v <- random_samples[,c(2:(1+r_F))]
    e <- random_samples[,c((2+r_F):(r_F+1+p_w))]
    e_z <- random_samples[,c((r_F+2+p_w):inno_dim)]

    F_t <- matrix(0, r_F, 1)
    for (i in c(1:num_samples)){
      F_t <- cbind(F_t, (F_t[,i] + v[i,]))
    }
    F_t <- F_t[,-1]

    B_Q <-  matrix(0, p_w, p_w)
    B_Q[seq(1, 7, by=2), 1] <- 1/2
    B_Q[seq(2 ,8, by=2), 2] <- 1/2
    for (j in 3:p_w) {
      B_Q[, j] <- rnorm(p_w)
    }
    for (j in 3:p_w) {
      v_w <- rnorm(p_w)

      for (i in 1:(j-1)) {
        proj <- sum(v_w * B_Q[,i]) * B_Q[,i]
        v_w <- v_w - proj
      }
      B_Q[,j] <- v_w / sqrt(sum(v_w^2))
    }

    B <- B_Q[,c((p_w-r_F+1):p_w)]
    Q_perp <- B_Q[,c(1:(p_w-r_F))]
    R_B <- diag(r_F)
    for (i in 1:(r_F-1)){
      for (j in c((i+1):r_F)){
        R_B[i,j] <- 0.5
      }
    }
    B <- B %*% R_B

    w <- matrix(0, p_w, num_samples)
    for (i in 1:num_samples){
      w[,i] <- B %*% F_t[,i] + e[i,]
    }

    z <- matrix(0, p_z, 1)
    for (i in c(1:num_samples)){
      z <- cbind(z, runif(p_z,0.4,0.6) * z[,i] + e_z[i,])
    }
    z <- z[,-1]

    break_points <- c()
    if (break_dis == 1){
      break_points <- c()
    } else {
      for (i in c(1:(break_dis-1))){
        break_points <- c(break_points, i * ceiling(num_samples/break_dis))
      }
    }

    per_sample <- num_samples / break_dis
    beta <- matrix(0, (p - r_F), break_dis)

    f_1 <- t(Q_perp) %*% w

    active_sta <- c(ceiling(p_z/5),ceiling(2*p_z/5),ceiling(3*p_z/5),ceiling(4*p_z/5))
    active_coint_w <- c((p_z + 1):(p_z + 8))
    active_coint <- c((p_z + 1):(p_z + 2))

    for (i in 1:break_dis){
      if (i%%2 == 0){
        beta[active_sta,i] <- c(.5, 1, 1, .5)
        beta[active_coint, i] <- rep(3,2)
      } else {
        beta[active_sta,i] <- c(1, .5, .5, 1)
        beta[active_coint, i] <- rep(1.5,2)
      }
    }

    X <- as.matrix(rbind(z,w))
    Fandz <- as.matrix(rbind(z,f_1))
    Y <- matrix(0, 1, 1)
    break_points_loop <- c(1, break_points, num_samples+1)
    for (i in 1:break_dis){
      Y <- cbind(Y,
                 t(beta[,i]) %*% Fandz[,c((break_points_loop[i]):(break_points_loop[i+1]-1))] +
                   u[c((break_points_loop[i]):(break_points_loop[i+1]-1))]
      )
    }
    Y <- as.matrix(Y)[1,c(2:(1+num_samples))]

list(y=Y,X=t(X),truth=break_points)}

run<-function(rep){
 dat<-generate();y<-dat$y;X<-dat$X;n<-length(y)
 selected<-new_sics(y,X,d)$selected;z<-X[,selected,drop=FALSE];scan<-lrs_candidates(y,z,h,1L)
 stopifnot(!is.null(scan$scores));centers<-scan$centers;avail<-rep(TRUE,length(centers))
 remove<-function(a,b)a & !(centers>=b-2*h & centers<b+2*h)
 avail<-remove(remove(avail,1L),n);ord<-integer()
 for(k in seq_len(ceiling(n/h))){ix<-which(avail);if(!length(ix))break;j<-ix[which.max(scan$scores[ix])];ord<-c(ord,centers[j]);avail<-remove(avail,centers[j])}
 stopifnot(!any(avail));rss<-vapply(0:length(ord),function(q)new_segment_rss(y,z,head(ord,q)),numeric(1));gain<--diff(rss)
 stopifnot(all(is.finite(gain)),all(gain>=-1e-7));ratios<-(gain[-1]+rho)/(gain[-length(gain)]+rho)
 list(rep=rep,ok=TRUE,M=length(ord),ratios=ratios)
}

render_figure2 <- function(res) {
eta <- .6
good<-Filter(function(x)isTRUE(x$ok),res);stopifnot(length(good)>0)
K<-max(vapply(good,function(x)x$M,numeric(1)));vals<-lapply(2:K,function(k)unlist(lapply(good,function(x)if(x$M>=k)x$ratios[k-1]else numeric())))
par(mar=c(4,4,3,1),font.lab=2)
boxplot(vals,col='lightblue',lwd=1.5,main='Boxplot of Stabilized RSS Ratios',xlab='RCRS search step (k)',ylab='RSS ratios',names=2:K,whisklty=1,staplelty=0,outline=FALSE)
abline(h=eta,lty=2,col='red');legend('topright',legend=expression(eta==0.6),lty=2,col='red',bty='n')
}

render_figure2(lapply(1:100,run))
