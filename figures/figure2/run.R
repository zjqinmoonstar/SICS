args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:3)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
here <- dirname(normalizePath(script))
dir.create(args[1], recursive=TRUE, showWarnings=FALSE)
destination <- normalizePath(args[1])
suppressPackageStartupMessages(library(MASS))
suppressPackageStartupMessages(library(jsonlite))
source(file.path(here,"..","..","appendix","c06","vendor_r06.R"))
RNGkind("Mersenne-Twister","Inversion","Rejection")
num_samples<-600L;j_p<-4L;r_F<-42L;break_dis<-5L;d<-21L;h<-24L;Ch<-2;rho<-sqrt(600);eta<-.6
generate<-function(seed){set.seed(seed)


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
 dat<-generate(202611050L+rep);y<-dat$y;X<-dat$X;n<-length(y)
 selected<-new_sics(y,X,d)$selected;z<-X[,selected,drop=FALSE];scan<-lrs_candidates(y,z,h,1L)
 stopifnot(!is.null(scan$scores));centers<-scan$centers;avail<-rep(TRUE,length(centers))
 remove<-function(a,b)a & !(centers>=b-2*h & centers<b+2*h)
 avail<-remove(remove(avail,1L),n);ord<-integer()
 for(k in seq_len(ceiling(n/h))){ix<-which(avail);if(!length(ix))break;j<-ix[which.max(scan$scores[ix])];ord<-c(ord,centers[j]);avail<-remove(avail,centers[j])}
 stopifnot(!any(avail));rss<-vapply(0:length(ord),function(q)new_segment_rss(y,z,head(ord,q)),numeric(1));gain<--diff(rss)
 stopifnot(all(is.finite(gain)),all(gain>=-1e-7));ratios<-(gain[-1]+rho)/(gain[-length(gain)]+rho)
 list(rep=rep,seed=202611050L+rep,ok=TRUE,M=length(ord),ratios=ratios)
}

from <- if(length(args)>=2L) as.integer(args[2]) else 1L
to <- if(length(args)>=3L) as.integer(args[3]) else 100L
stopifnot(1L<=from,from<=to,to<=100L)
res <- lapply(seq.int(from,to), run)
path <- file.path(destination,sprintf("ratios_%03d_%03d.json",from,to))
write_json(res,path,digits=17,auto_unbox=TRUE)
if(from==1L && to==100L) {
  source(file.path(here,"render.R"),local=TRUE)
  render_figure2(res,file.path(destination,"figure2.png"))
}
