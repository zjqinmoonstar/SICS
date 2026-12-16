args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
dir.create(args[1], recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(args[1], mustWork=TRUE)
library(MASS)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261122L)
nrep<-100L; n<-600L; p<-144L
probe<-c(1L,50L,100L)
raw<-sq<-pear<-matrix(NA_real_,nrow=p,ncol=nrep)
delta<-setNames(numeric(length(probe)),probe)
generate<-function(){
 num_samples<-600L; j_p<-4L; r_F<-(2L+j_p)*ceiling(log(num_samples)); break_dis<-4L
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
scores<-data.frame(replication=rep(seq_len(nrep),each=p),predictor_index=rep(seq_len(p),nrep),
                   canonical_raw=as.vector(raw),canonical_squared=as.vector(sq),abs_pearson=as.vector(pear))
write.csv(scores,file.path(out,"figure1_scores.csv"),row.names=FALSE)

source(file.path(dirname(script), "render.R"), local=TRUE)
render_figure1(scores, file.path(out,"figure1.png"))
