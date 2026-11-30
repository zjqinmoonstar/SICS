.libPaths(c("C:/Users/86180/AppData/Local/R/win-library/4.4",.libPaths()))
library(MASS);library(jsonlite)
source('empirical51_jointCV_20261105/vendor_r06.R')
base<-'ratio_A188_insert_20261105/ratio_illustration'
num_samples<-600L;j_p<-4L;r_F<-42L;break_dis<-5L;d<-21L;h<-24L;Ch<-2;rho<-sqrt(600);eta<-.6
generate<-function(seed){set.seed(seed)
    # Dimension Before reduction
    
    p_z <- ceiling(j_p*(num_samples)^0.45)
    p_w <- ceiling(j_p*(num_samples)^0.45)
    p <- p_w + p_z
    p_z_copy <- p_z
    p_w_copy <- p_w
    
    # 生成innovations随机样本
    inno_dim <- 1+p_z+r_F+p_w # dim u + dim z + dim v + dim e
    mean_vector <- rep(0, inno_dim)
    cov_matrix <- 2*diag(inno_dim)
    random_samples <- mvrnorm(num_samples, mu = mean_vector, Sigma = cov_matrix)
    u <- random_samples[,1] # u
    v <- random_samples[,c(2:(1+r_F))] # v
    e <- random_samples[,c((2+r_F):(r_F+1+p_w))] # 单位根部分innovation
    e_z <- random_samples[,c((r_F+2+p_w):inno_dim)] # 平稳部分innovation 
    
    # non-stationary factor F
    F_t <- matrix(0, r_F, 1)
    for (i in c(1:num_samples)){
      F_t <- cbind(F_t, (F_t[,i] + v[i,]))
    }
    F_t <- F_t[,-1]
    
    # generate a orthogonal B_Q
    B_Q <-  matrix(0, p_w, p_w)
    B_Q[seq(1, 7, by=2), 1] <- 1/2      # 第1列：1,3,5,7位置为1/2
    B_Q[seq(2 ,8, by=2), 2] <- 1/2      # 第2列：2,4,6,8位置为1/2
    for (j in 3:p_w) {
      B_Q[, j] <- rnorm(p_w)  # 随机填充列向量
    }
    for (j in 3:p_w) {
      v_w <- rnorm(p_w)
      # Gram-Schmidt
      for (i in 1:(j-1)) {
        proj <- sum(v_w * B_Q[,i]) * B_Q[,i]
        v_w <- v_w - proj
      }
      B_Q[,j] <- v_w / sqrt(sum(v_w^2))
    }
    
    # generate B
    B <- B_Q[,c((p_w-r_F+1):p_w)]
    Q_perp <- B_Q[,c(1:(p_w-r_F))]
    R_B <- diag(r_F)
    for (i in 1:(r_F-1)){
      for (j in c((i+1):r_F)){
        R_B[i,j] <- 0.5 
      }
    }
    B <- B %*% R_B
    
    # nonstationary vector w
    w <- matrix(0, p_w, num_samples)
    for (i in 1:num_samples){
      w[,i] <- B %*% F_t[,i] + e[i,]
    }
    
    # stationary vector z
    z <- matrix(0, p_z, 1)
    for (i in c(1:num_samples)){
      z <- cbind(z, runif(p_z,0.4,0.6) * z[,i] + e_z[i,])  
    }
    z <- z[,-1]
    
    # Structural Breaks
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
    
    # cointegrated vector f_{1t}
    f_1 <- t(Q_perp) %*% w
    
    # active predictor indices
    active_sta <- c(ceiling(p_z/5),ceiling(2*p_z/5),ceiling(3*p_z/5),ceiling(4*p_z/5))
    active_coint_w <- c((p_z + 1):(p_z + 8))
    active_coint <- c((p_z + 1):(p_z + 2))
    
    # coefficients
    for (i in 1:break_dis){
      if (i%%2 == 0){
        beta[active_sta,i] <- c(.5, 1, 1, .5)
        beta[active_coint, i] <- rep(3,2)#/1.5
      } else {
        beta[active_sta,i] <- c(1, .5, .5, 1)
        beta[active_coint, i] <- rep(1.5,2)#/1.5
      }
    }
    # Generate Y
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
 low<-which(ratios<=eta)+1L;q<-if(length(low))max(low)-1L else length(ord)
 fit<-new_two_ic(y,X,selected,sort(head(ord,q)),rho,function(ni)1.5*sqrt(ni))
 saveRDS(list(data=dat,selected=selected,order=ord,rss=rss,gain=gain,ratios=ratios,q=q,fit=fit),file.path(base,sprintf('rep%03d.rds',rep)))
 list(rep=rep,seed=202611050L+rep,ok=TRUE,M=length(ord),order=ord,rss=rss,gain=gain,ratios=ratios,q=q,breaks_IC1=fit$breaks,IC2_done=TRUE)
}
res<-lapply(1:100,function(i){f<-file.path(base,sprintf('rep%03d.json',i));if(file.exists(f))return(fromJSON(f));ans<-tryCatch(run(i),error=function(e)list(rep=i,ok=FALSE,error=conditionMessage(e)));write_json(ans,f,digits=17,auto_unbox=TRUE);cat(i,ans$ok,'\n');flush.console();ans})
write_json(res,file.path(base,'RESULTS.json'),digits=17,auto_unbox=TRUE)
good<-Filter(function(x)isTRUE(x$ok),res);stopifnot(length(good)>0)
K<-max(vapply(good,function(x)x$M,integer(1)));vals<-lapply(2:K,function(k)unlist(lapply(good,function(x)if(x$M>=k)x$ratios[k-1]else numeric())))
png(file.path(base,'rssr_plot.png'),width=1440,height=960,res=192)
par(mar=c(4,4,3,1),font.lab=2)
boxplot(vals,col='lightblue',lwd=1.5,main='Boxplot of Stabilized RSS Ratios',xlab='k',ylab='RSS ratios',names=2:K,whisklty=1,staplelty=0,outline=TRUE)
abline(h=eta,lty=2,col='red');legend('topright',legend=expression(eta==0.6),lty=2,col='red',bty='n')
mtext(paste('n =',paste(lengths(vals),collapse=', ')),side=3,line=.1,cex=.65);dev.off()
