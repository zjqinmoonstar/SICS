rm(list = ls())
library(MASS)
library(tseries)
library(psych)
library(pracma)
library(tidyverse)
library(ggplot2)

################################

num_samples <- 600  # 样本量T
iterations <- 100 # 迭代次数
results <- list()

for (j_p in 4:4){
  radius <- (j_p-1)*ceiling(log(num_samples)) # d_T
  r_F <- (2+j_p)*ceiling(log(num_samples)) # r_F
  h_T <- ceiling(10*(num_samples)^0.2)  # h_T
  thres_screening_sis <- radius 
  
  candidate_cr <- c() #记录SIS估计coverage rate CR
  candidate_set <- matrix(0, ceiling(num_samples / radius), iterations) # 记录hat hat S
  candidate_set_rs <- matrix(0, ceiling(num_samples / radius), iterations) # 记录hat S
  candidate_hd <- c() #记录变点估计距离
  rmse_series <- c() #记录系数估计均方误差
  sr <- c() #记录变点个数估计准度
  sr_rs <- 0 # 初筛变点即精确的次数
  break_dis <- 5 # m_0 + 1
  lambda_b <- 1 # IC_1 tuning parameter
  
  candidate_initial_sis <- matrix(0, 2*ceiling(j_p*(num_samples)^0.45), 1) # record, 148 can be replaced with other number
  candidate_initial_sis_pear <- matrix(0, 2*ceiling(j_p*(num_samples)^0.45), 1) # record, 148 can be replaced with other number
  rssr_set <- matrix(0, 20, iterations) # record, 20 can be replaced with other number
  var_list_set <- matrix(0, 35, iterations) # record, 35 can be replaced with other number
  
  ## Functions
  
  d_ab <- function(A,B){
    b_dis <- c()
    for (i in B){
      dis <- c()
      for (j in A){
        dis <- c(dis, abs(i-j))
      }
      min_dis <- min(dis)
      b_dis <- c(b_dis, min_dis)
    }
    return(max(b_dis))
  } 
  
  hd <- function(A,B){
    return(max(d_ab(A,B),d_ab(B,A)))
  } # Hausdorff distance
  
  BIC <- function(sigma, Q, p_1){
    return(num_samples * sigma + Q * lambda_b * sqrt(num_samples))
  }
  
  breve_S <- function(S){
    Shat <- c()
    for (t in c(S,num_samples)){
      Shat <- union(Shat, seq((t - ceiling(1.25*h_T)), (t + floor(1.25*h_T)), 1))
    }
    Shat <- Shat[which(Shat > 0)]
    Shat <- Shat[which(Shat <= num_samples)]
    return(Shat)
  }
  
  reg_beta <- function(Xd,Yd){
    return(solve(t(Xd) %*% Xd) %*% t(Xd) %*% Yd)
  }
  
  reg_sigma <- function(Xd,Yd,times){
    return((1/times) * (t(Yd) %*% Yd - t(Yd) %*% Xd %*% reg_beta(Xd, Yd)))
  }
  
  ## loops
  
  for (k in 1:iterations){
    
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
    
    # SICS
    sis_candidate <- c(1:(nrow(X)))
    series_sis <- c()
    series_pear <- c()
    for (i in 1:nrow(X)){
      series_pear <- c(series_pear, abs(cor(X[i,],Y)))
    }
    for (item in sis_candidate){
      series_sis <- c(series_sis,
                      cancor(t(X[sis_candidate[which(sis_candidate != item)],]),Y)$cor
      )
    }
    top_c_indices <- order(series_sis, decreasing = FALSE)
    sis <- head(top_c_indices, thres_screening_sis)
    ##plot(series_sis)
    
    # regressors after dimension reduction
    p <- length(sis)
    ssis <- sis[which(sis <= p_z)]
    csis <- sis[which(sis > p_z)]
    p_z <- length(ssis)
    p_w <- length(csis)
    
    # new predictors
    X <- X[sis,]
    
    # high-dim sparse design matrix
    GL_X <- matrix(0, num_samples, (num_samples * p))
    for (i in c(1:num_samples)){
      GL_X[i,c(1:(i*p))] <-  rep(t(X[,i]),i)
    }
    
    # RRS
    S_breaks <- c(1)
    S_pre <- c((h_T+1):(num_samples-h_T))
    sigma <- var(Y)
    GF_0 <- GL_X[,c(1:p)]
    frs <- c(sigma)
    frs_ratio <- c()
    frs_div <- c()
    
    RSS_series <- matrix(0, 2, 1)
    for (point in S_pre){
      RSS_series <- cbind(RSS_series,
                          c(point, reg_sigma(t(X[,c((point - h_T):(point+h_T-1))]), Y[c((point - h_T):(point+h_T-1))], (2*h_T)))
      )
    }
    RSS_series <- RSS_series[,-1]
    ##plot(RSS_series[2,])
    
    while (length(S_breaks) < 2*log(num_samples)){  # M_T=2\log T
      if (all(S_pre %in% breve_S(S_breaks))){break}
      t_pre <- RSS_series[1,which.max(RSS_series[2,])]
      S_breaks <- c(S_breaks, t_pre)
      for (item in 1:ncol(RSS_series)){
        if (RSS_series[1,item] %in% breve_S(S_breaks)){RSS_series[2,item]<-0}
      }
      ##plot(RSS_series[2,])
      
      GF_0 <- cbind(GF_0, GL_X[,c((1+p*(t_pre - 1)):(p*t_pre))])
      frs <- c(frs, reg_sigma(GF_0, Y, num_samples))
      frs_div <- c(frs_div, (frs[length(frs)-1] - frs[length(frs)]))
      frs_len <- length(frs_div)
      if (frs_len > 1){
        frs_ratio <- c(frs_ratio, frs_div[frs_len] / frs_div[frs_len-1])
        
      }
      frs_min <- which.min(frs_ratio)
    }
    #plot(frs_ratio)
    rssr_set[c(1:length(frs_ratio)),k] <- frs_ratio
    S_breaks <- S_breaks[1:(frs_min+2)]
    S_breaks_frs <- S_breaks
    candidate_set_rs[c(1:length(S_breaks)),k] <- S_breaks
    if (length(S_breaks_frs) == break_dis){sr_rs <- sr_rs + 1}
    
    # IC_1 elimination
    bic <- c(BIC(reg_sigma(GF_0[,c(1:(ncol(GF_0)))],Y,num_samples),length(S_breaks),p))
    while (T){
      bic_ite <- c()
      for (item3 in S_breaks){
        S_breaks_without_item3 <- S_breaks[which(S_breaks != item3)]
        q <- length(S_breaks) - 1
        GF_bes <- GL_X[,c(1)]
        for (item4 in S_breaks_without_item3){
          GF_bes <- cbind(GF_bes, GL_X[,c(((item4 - 1) * p + 1):(item4 * p))])
        }
        GF_bes <- GF_bes[,c(2:ncol(GF_bes))]
        bic_ite <- c(bic_ite, BIC(reg_sigma(GF_bes,Y,num_samples),q,p))
      }
      bic <- c(bic, min(bic_ite))
      bic_item <- which.min(bic_ite)
      if (bic[length(bic)] > bic[length(bic)-1]){
        break
      } else {
        S_breaks <- S_breaks[-bic_item]
      }
      if (length(S_breaks) == 1){break}
    }
    S_breaks <- sort(S_breaks)
    if (S_breaks[1] == 1){S_breaks <- S_breaks[-c(1)]}
    if (length(S_breaks) == 0){
      sr <- c(sr, 0)
      next}
    candidate_set[c(1:length(S_breaks)),k] <- S_breaks
    
    # IC_2 elimination
    beta <- rbind(beta,matrix(0,r_F,break_dis))
    for (i in 1:8){
      if (break_dis == 5){beta[active_coint_w[i],] <- c(0.75, 1.5, 0.75, 1.5, 0.75)}
      if (break_dis == 4){beta[active_coint_w[i],] <- c(0.75, 1.5, 0.75, 1.5)}
      if (break_dis == 3){beta[active_coint_w[i],] <- c(0.75, 1.5, 0.75)}
      if (break_dis == 1){beta[active_coint_w[i],] <- c(0.75)}
    } 
    sort_breaks <- sort(c(1,S_breaks))
    var_list <- list()
    coef_list <- list()
    for (peri in 1:length(sort_breaks)){
      if (peri == length(S_breaks) + 1){period <- c(sort_breaks[peri]:num_samples)} else {
        period <- c(sort_breaks[peri]:sort_breaks[peri+1])}
      Y_period <- Y[period]
      X_period <- X[,period]
      T_period <- length(period)
      vari_period <- c(1:nrow(X))
      bic_period <- c(
        1.5 * nrow(X) / sqrt(T_period) +
          reg_sigma(t(X_period), Y_period, T_period) # IC_2 = RSS + 1.5 * sqrt(hat{t}_i-hat{t}_{i-1}) * |Q|
      )
      while (T){
        bic_period_ite <- c()
        for (vari in vari_period){
          if (length(vari_period) <= 2){break}
          vari_period_di <- vari_period[-which(vari_period == vari)]
          X_di <- X_period[vari_period_di,]
          bic_period_ite <- c(bic_period_ite, 
                              1.5 * nrow(X_di) / sqrt(T_period) +
                                reg_sigma(t(X_di), Y_period, T_period)
          )
        }
        if (min(bic_period_ite) < bic_period[length(bic_period)]){
          vari_period <- vari_period[-which.min(bic_period_ite)]
          bic_period <- c(bic_period, min(bic_period_ite))
        } else {
          var_list <- append(var_list, list(vari_period))
          coef_list <- append(coef_list, list(reg_beta(t(X_period[vari_period,]), Y_period)[,1]))
          break
        }
      }
    }
    
    # RMSE
    
    if (length(var_list) == break_dis){
      sr <- c(sr, 1)
      true_coef <- list()
      for (i in 1:length(var_list)){
        var_period <- sis[var_list[[i]]]
        true_coef <- append(true_coef, 
                            list(beta[var_period,i])
        )
      } 
      rmse <- 0
      for (i in c(1:length(true_coef))){
        rmse <- rmse + sum((true_coef[[i]] - coef_list[[i]])^2)
      }
      rmse <- sqrt(rmse/length(true_coef))
      rmse_series <- c(rmse_series, rmse)
    } else {
      sr <- c(sr, 0)
    }
    
    # record
    candidate_hd <- c(candidate_hd, hd(S_breaks, break_points))
    candidate_cr <- c(candidate_cr, 
                      1-(length(setdiff(c(active_sta,active_coint),sis)))/
                        (length(c(active_sta,active_coint)))
    )
    var_list_set[c(1:length(sis[var_list[[1]]])),k] <- sis[var_list[[1]]]
    candidate_initial_sis <- cbind(candidate_initial_sis, series_sis)
    candidate_initial_sis_pear <- cbind(candidate_initial_sis_pear, series_pear)
    print(k)
  }
  
  results[[paste(round(mean(candidate_cr)*100, 1),
                 mean(sr),
                 round(mean(candidate_hd)/num_samples*100, 1), # Tu and Xie HD * 100
                 round(mean(rmse_series), 1))]] <- c(j_p-1, num_samples, break_dis - 1)
}
View(results)
# Plot breaks
ploot <- T
if (ploot){
  data_break <- candidate_set[candidate_set > 0]
  freq_table <- table(factor(data_break, levels = 1:num_samples)) 
  
  # 基础直方图绘制
  par(mar = c(5,5,3,1))  # 设置边距
  hist(data_break, 
       breaks = 0:600,    # 为每个整数创建独立分组[4,8](@ref)
       col = "#74c0fc", 
       border = "white",
       main = "Frequency of Estimated Locations of Breaks", 
       xlab = "Time Point",
       ylab = "Frequency",
       ylim = c(0,25),
       xlim = c(0,600),
       xaxt = "n",        # 关闭默认x轴刻度
       freq = TRUE)       # 显示绝对频率
  
  # 自定义x轴刻度
  axis(1, at = seq(0,num_samples,50), labels = seq(0,num_samples,50))  # 每50单位显示主刻度[1](@ref)
  # 添加网格线
  grid(nx = NA, ny = NULL, col = "gray90", lty = 1)
  
  # Plot gcc
  
  # 计算行统计量
  row_stats <- t(apply(candidate_initial_sis, 1, function(x) {
    m <- mean(x)
    se <- sd(x)/sqrt(length(x))
    c(mean = m, 
      ci_lower = m - qt(0.95, df=iterations-1)*se,
      ci_upper = m + qt(0.95, df=iterations-1)*se)
  }))
  
  # 基础图形绘制
  par(mar = c(5,5,2,1), font.lab=2)
  boxplot(t(candidate_initial_sis), col="lightblue", lwd=1, range = 0.7,
          main = "Distribution of (Sample) Canonical Correlations",
          xlab = "Predictor index", ylab = "Canonical Correlations", 
          whisklty = 5, staplelty = 2, outline=F) # 调整箱线图样式
  
  # Plot RSS ratios
  
  # 计算行统计量
  period.rssr <- 2:7
  row_stats <- t(apply(rssr_set[period.rssr,], 1, function(x) {
    m <- mean(x)
    se <- sd(x)/sqrt(length(x))
    c(mean = m, 
      ci_lower = m - qt(0.95, df=iterations-1)*se,
      ci_upper = m + qt(0.95, df=iterations-1)*se)
  }))
  
  # 基础图形绘制
  par(mar = c(4,4,2,1), font.lab=2) 
  boxplot(t(rssr_set[period.rssr,]), col="lightblue", lwd=1.5,
          main = "Boxplot of Estimated RSS ratios",
          xlab = "k", ylab = "RSS ratios", names = factor(period.rssr, 
                                                          levels = period.rssr,
                                                          labels = period.rssr + 1),
          whisklty = 1, staplelty = 0, outline=F) 
  
  # 添加均值点（红色菱形）
  # points(1:5, row_stats[,1], pch=18, cex=1.5, col="red")
  
  
  # 添加图例
  legend("topleft", legend = c("Mean"),
         pch = c(18, NA), lty = c(NA,1),
         col = c("red"), pt.cex = c(1.5,1),
         bg = "white")
  
  # 基础图形绘制
  par(mar = c(5,5,2,1), font.lab=2)
  boxplot(t(candidate_initial_sis_pear), col="lightblue", lwd=1, range = 0.7,
          main = "Distribution of Absolute Pearson Correlations",
          xlab = "Predictor index", ylab = "Absolute Pearson Correlations", 
          whisklty = 5, staplelty = 2, outline=F) # 调整箱线图样式
}