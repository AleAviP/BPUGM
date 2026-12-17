BIC_Bpugm <- function(Omega_l, S_l, R_l, Theta, n_l) {
  ############################
  # Calculate BIC for GemBag #
  ############################
  
  k <- length(n_l)
  BIC <- 0
  for (i in 1:k){
    Omega <- Omega_l[[i]]
    S <- S_l[[i]]
    R <- R_l[[i]]
    n <- n_l[i]
    
    p_n <- nrow(Omega)
    R1 <- diag(1,p_n)
    R1[R>0.5] <- 1
    if(min(eigen(Omega*R1)$values) > 0){
      #BIC <- BIC + n*(sum(diag(S%*%(Omega*R1)))-log(det(Omega*R1)))+
      #  (log(n))*(sum(R>0.5)/2) + 
      #  ifelse(k!=1, (log(n))*(sum(Theta>0.5)/2),0)
      #BIC <- BIC + n*(sum(diag(S%*%(Omega)))-log(det(Omega)))+(log(n))*(sum(R>0.5)/2)
      BIC <- BIC + n*(sum(diag(S%*%(Omega)))-log(det(Omega)))+(log(n))*(sum(R>0)/2)
    }else{
      return(Inf)
    }
  }
  return(BIC)
}

Tune_Bpugm<-function(Y_l, X_l, 
                     Beta_ini,Omega_ini, 
                     n_l, v0_l, v1_l,
                     l0_l,l_1,
                     p_1, p_2,
                     p_3,p_4, maxiter) {
  ####################################################
  # Select tuning parameters for GemBag based on BIC #
  ####################################################
  
  BIC = plyr::llply(.data = 1:length(l0_l), .fun = function(k){
    print(k)
    do.call("rbind",plyr::llply(.data = 1:length(v0_l), .fun = function(i){
      do.call("c",plyr::llply(.data = 1:length(v1_l), .fun = function(j){
        tmp <- Bpugm(Y_l = Y_l, 
                     X_l = X_l,
                     Beta_ini = Beta_ini,
                     Omega_ini = Omega_ini,
                     n_l   = n_l, 
                     v_0 = v0_l[i], 
                     v_1 = v1_l[j], 
                     l_0 = l0_l[k], 
                     l_1 = l_1, 
                     tau = v0_l[i], 
                     p_1 = p_1, 
                     p_2 = p_2,
                     p_3 = p_3,
                     p_4 = p_4,
                     maxiter=maxiter)
        S_l = plyr::llply(.data = 1:length(n_l), .fun = function(x){
          cov_Y(Y_hat(Y_l[[x]],X_l[[x]],tmp$Beta[[x]]))
          #cov_Y(Y_hat(Y_l[[x]],X_l[[x]],tmp$Beta[[x]]*(tmp$Theta>.5)))
        }, .parallel = FALSE)
        return(BIC_Bpugm(tmp$Omega, S_l, tmp$R, tmp$Theta, n_l))
      }, .parallel = FALSE))
    }, .parallel = FALSE))
  }, .parallel = FALSE)
  
  ind_l = max(c(1:length(l0_l))[unlist(lapply(BIC,min))==min(unlist(lapply(BIC,min)))])
  idx <- which(BIC[[ind_l]] == min(BIC[[ind_l]], na.rm = T), arr.ind = TRUE)
  
  return(list(l0 = l0_l[ind_l], 
              v0 = v0_l[idx[1]], 
              v1 = v1_l[idx[2]], 
              val = BIC[[ind_l]][idx[1], idx[2]], 
              vals = BIC))
}
