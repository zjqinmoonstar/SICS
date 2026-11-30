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
    
