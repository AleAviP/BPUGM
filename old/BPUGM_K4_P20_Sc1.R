rm(list=ls())

#####Libaries####
library(parallel)
library(MASS)
library(ggplot2)
library(JGL)
library(glmnet)
library(pROC)

#####Bayesian codes####
source('BIC_GemBag.R')
source('BIC_Bpugm.R')
Rcpp::sourceCpp("GemBag-fun.cpp")
Rcpp::sourceCpp("Bpugm-fun.cpp")

#####Frequentist code####
source('Freq-Pugm-fun-V1.R')

#####FGL and GGL tunning#####
source('fgl_ggl_tune.R')

#####Parameters#####
set.seed(123)
p  = 20
s  = 0.01
k  = 4
pr = c(0.5,0.5)
n  = 50
beta_samp = c(-1,1,0)
sims = 100 #sims per server
U=1
Q=1
# List of hyperparameters for GemBag and Pugm
v0_l <- c(0.25, 0.5, 0.75, 1) * sqrt(1/n/log(p))
v1_l <- c(2.5, 5, 7.5, 10) * sqrt(1/n/log(p))
l0_l <- exp(seq(-10, -1, length.out = 10))
#Fixed hyperparameters for GemBag and Pugm
l1 <- 5
p1 <- 0.5
p2 <- 0.5
#p3 <- 1
p3 <- 0.5
p4 <- p3^4/(p3^4+(1-p3)^4)
#List of parameters for fgl and ggl
grid    = seq(0,1,by=.1)
lambda1 = rep(grid,length(grid))
lambda2 = rep(grid,each=length(grid))

Sigma.s = Sigma(p,k,s,constr="precision",vec_samp =beta_samp)

true.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
  edges(Sigma.s$Sigma.s[[j]])
}, .parallel = FALSE))
length(true.edges)

X_l = plyr::llply(.data = 1:k, .fun = function(x){
  t(t(rep(1,n)))
}, .parallel = FALSE)

t5<-Sys.time()
Out=plyr::llply(.data = 1:sims,function(a){
set.seed(a)
  print("Simulation")
  print(a)
  G = gen.data(Sigma.s$m,Sigma.s$Sigma.s,n)
  
  GnoX = plyr::llply(.data = 1:k, .fun = function(i){
    as.matrix(G[G$X==(i-1),colnames(G)!="X"])
  }, .parallel = FALSE)
  
  GcovX = plyr::llply(.data = 1:k, .fun = function(i){
      cov(GnoX[[i]])
    }, .parallel = FALSE)
  

  Beta_MLE <- list()
  Beta_MLE[[1]] <- matrix(0,p,1)
  Beta_MLE[[2]] <- as.matrix(t(lm(GnoX[[2]]~X_l[[2]]-1)$coefficients))
  Beta_MLE[[3]] <- as.matrix(t(lm(GnoX[[3]]~X_l[[3]]-1)$coefficients))
  Beta_MLE[[4]] <- as.matrix(t(lm(GnoX[[4]]~X_l[[4]]-1)$coefficients))
  

  #####Running fgl and ggl####
  ## run FGL:
  print("Tunning fgl")
  fgl.tunning = Tune_fgl(GnoX,grid)
  fgl.results = JGL(Y=GnoX,penalty="fused",lambda1=fgl.tunning$lambda1,
                    lambda2=fgl.tunning$lambda2,return.whole.theta=TRUE)
  ## run ggl:
  print("Tunning ggl")
  ggl.tunning = Tune_ggl(GnoX,grid)
  ggl.results = JGL(Y=GnoX,penalty="group",lambda1=ggl.tunning$lambda1,
                    lambda2=ggl.tunning$lambda2,return.whole.theta=TRUE)
  
  #### Getting the edges
  fgl.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
    edges(fgl.results$theta[[j]])
  }, .parallel = FALSE))
  
  ggl.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
    edges(ggl.results$theta[[j]])
  }, .parallel = FALSE))
  
  #### TPR and TNR 
  fgl.cm  = caret::confusionMatrix(data=factor(c(fgl.edges)!=0,
                                               levels = c("TRUE","FALSE")), 
                                   reference = factor(c(true.edges)!=0,
                                                      levels = c("TRUE","FALSE")))
  fgl.out = c(fgl.cm$overall,fgl.cm$byClass)
  
  fgl.auc =auc((c(true.edges)!=0)*1,
               c((fgl.edges)!=0)*1)
  
  ggl.cm  = caret::confusionMatrix(data=factor(c(ggl.edges)!=0,
                                               levels = c("TRUE","FALSE")), 
                                   reference = factor(c(true.edges)!=0,
                                                      levels = c("TRUE","FALSE")))
  ggl.out = c(ggl.cm$overall,ggl.cm$byClass)
  
  ggl.auc =auc((c(true.edges)!=0)*1,
               c((ggl.edges)!=0)*1)
  
  #####Running freq pugm model####
  upgm.fit = UPGM(G,Sigma.s,n,U,Q,k,type="undirected",strategy="AND")
  
  upgm.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
    edges(upgm.fit$Beta[[j+1]])
  }, .parallel = FALSE))
  
  upgm.cm  = caret::confusionMatrix(data=factor(c(upgm.edges)!=0,
                                               levels = c("TRUE","FALSE")), 
                                   reference = factor(c(true.edges)!=0,
                                                      levels = c("TRUE","FALSE")))
  upgm.out = c(upgm.cm$overall,upgm.cm$byClass)
  
  upgm.auc =auc((c(true.edges)!=0)*1,
                c((upgm.edges)!=0)*1)
  #####Running Bayesian pugm model####
  Beta_FPUGM <- list()
  Beta_FPUGM[[1]] <- matrix(0,p,1)
  Beta_FPUGM[[2]] <- matrix(upgm.fit$Beta[[1]][,1],p,1)
  Beta_FPUGM[[3]] <- matrix(upgm.fit$Beta[[1]][,2],p,1)
  Beta_FPUGM[[4]] <- matrix(upgm.fit$Beta[[1]][,3],p,1)
  
  Omega_FPUGM <- list()
  Omega_FPUGM[[1]] <- upgm.fit$Beta[[2]]
  Omega_FPUGM[[2]] <- upgm.fit$Beta[[3]]
  Omega_FPUGM[[3]] <- upgm.fit$Beta[[4]]
  Omega_FPUGM[[4]] <- upgm.fit$Beta[[5]]
  
  print("Tunning pugm")
  hyper_Bpugm <- Tune_Bpugm(Y_l = GnoX, 
                            X_l = X_l,
                            Beta_ini = Beta_FPUGM,
                            Omega_ini= Omega_FPUGM,
                            n_l=rep(n, k),
                            v0_l, v1_l,
                            l0_l,l1,
                            p1,p2, p3,p4,
                            maxiter=20)
  pugm.res <-Bpugm(Y_l = GnoX, 
                   X_l = X_l,
                   Beta_ini = Beta_FPUGM,
                   Omega_ini= Omega_FPUGM,
                   n=rep(n, k), 
                   v_0=hyper_Bpugm$v0, 
                   v_1=hyper_Bpugm$v1, 
                   l_0 = hyper_Bpugm$l0, 
                   l_1 = l1, 
                   tau = hyper_Bpugm$v0, 
                   p_1 = p1, 
                   p_2 = p2,
                   p_3 = p3,
                   p_4 = p4,
                   maxiter=20)
  ####Post-processing Omega####
  pugm.edges = plyr::llply(.data = 1:4, .fun = function(l){do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
    edges(pugm.res$Omega[[j]]*(pugm.res$R[[j]]>c(0,.25,.5,.75)[l]))
  }, .parallel = FALSE))})
  
  pugm.cm  = plyr::llply(.data = 1:4, .fun = function(l){
    caret::confusionMatrix(data=factor(c(pugm.edges[[l]])!=0,
                                       levels = c("TRUE","FALSE")), 
                           reference = factor(c(true.edges)!=0,
                                              levels = c("TRUE","FALSE")))
    })
  
  pugm.out = do.call("rbind",plyr::llply(.data = 1:4, .fun = function(l){
    c(pugm.cm[[l]]$overall,pugm.cm[[l]]$byClass)
  }))
  
  pugm.auc =auc((c(true.edges)!=0)*1,
                c((pugm.edges[[1]])!=0)*1)
  #####Running GemBag####
  hyper_GemBag <- Tune_GemBag(v0_l, v1_l, GcovX, 
                              rep(n, k), maxiter=20, p1, p3)
  
  # Output:
  #   Omega: estimated precision matrices
  #   R: estimated posterior inclusion probabilities
  #   Sigma: estimated covariance matrices
  gembag.res <- GemBag(S_l= GcovX, 
                       n=rep(n, k), 
                       v_0=hyper_GemBag$v0, 
                       v_1=hyper_GemBag$v1, 
                       tau=hyper_GemBag$v0, 
                       p_1=p1, p_2=p3,
                       maxiter=20)
  names(gembag.res) <- c('Omega', 'R', 'Sigma')
  
  gembag.edges2 = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
    edges(gembag.res$Omega[[j]])
  }, .parallel = FALSE))

  gembag.cm2  = caret::confusionMatrix(data=factor(c(gembag.edges2)!=0,
                                                  levels = c("TRUE","FALSE")),
                                      reference = factor(c(true.edges)!=0,
                                                         levels = c("TRUE","FALSE")))
  gembag.out2 = c(gembag.cm2$overall,gembag.cm2$byClass)
  
  gembag.auc2 =auc((c(true.edges)!=0)*1,
                  c((gembag.edges2)!=0)*1)
  
  ####Post-processing Omega####
  gembag.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
    edges(gembag.res$Omega[[j]]*(gembag.res$R[[j]]>.5))
  }, .parallel = FALSE))
  
  gembag.cm  = caret::confusionMatrix(data=factor(c(gembag.edges)!=0,
                                                  levels = c("TRUE","FALSE")), 
                                      reference = factor(c(true.edges)!=0,
                                                         levels = c("TRUE","FALSE")))
  gembag.out = c(gembag.cm$overall,gembag.cm$byClass)
  
  gembag.auc =auc((c(true.edges)!=0)*1,
                c((gembag.edges)!=0)*1)
  
  out <- rbind(pugm = c(pugm.out[1,],AUC=pugm.auc),
               gembag = c(gembag.out,AUC=gembag.auc),
               fgl  = c(fgl.out,AUC=fgl.auc),
               ggl  = c(ggl.out,AUC=ggl.auc))
  return(out)
  
   #Time difference of 23.16935 secs
})
t6<-Sys.time()
print(t6-t5)


