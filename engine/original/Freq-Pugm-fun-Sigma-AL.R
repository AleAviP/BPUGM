Sigma.AL <- function(p,k,s,pr,constr){
  
  S<-list(c())
  
  M<-diag(p)
  
  B<-matrix(0,p,p)
  
  lb<-length(B[upper.tri(B)])
  
  psumB<-round(s*lb)
  
  vpos<-sample(1:lb,psumB)
  
  v<-rep(0,lb)
  
  v[vpos]<-1
  
  B[upper.tri(B)]<-v
  
  for (i in 1:p){
    
    for (j in (1:p)){
      
      if(j>i & B[i,j]==1){
        
        M[i,j]<- runif(1,0.1,0.4)*sample(c(-1,1),1)
        
        M[j,i]<-M[i,j]
        
      }
      
    }
    
  }
  
  
  M1<-M
  
  for (i in 1:p){
    
    T<-1.5*sum(abs(M[i,-i]))
    
    if (T!=0){
      
      for (j in (1:p)){
        
        if(j!=i){
          
          M1[i,j]<- M[i,j]/T
          
        }
        
      }
    }
  }
  
  
  A<-(M1+t(M1))/2  
  
  A<-solve(A)
  
  S[[1]]<-diag(p)
  
  for (i in 1:p){
    
    for (j in (1:p)){
      
      if(j==i){
        
        S[[1]][i,j]<- A[i,j]/sqrt(A[i,i]%*%A[j,j])
        
      } else {
        
        S[[1]][i,j]<- (0.6*A[i,j])/sqrt(A[i,i]%*%A[j,j])
        
      }
      
    }
    
  }
  
  
  
  if (constr=="precision"){
    
    
    m<-list(c())
    
    mlwf<-list(c())
    
    Sp<-S
    
    Sp[[1]]<-solve(S[[1]])
    
    spars<-c()
    
    magn<-c()
    
    mlwf[[1]]<-rep(0,p) # vector of betaX LWF (p x 1)
    
    nof<-sample(1:p,1)  # number of betaX LWF!=0
    
    pnof<-sample(1:p,nof) # for which nodes betaX LWF!=0
    
    posb0<-c(1:p)[-pnof] # positions of betaX LWF!=0
    
    adj.X<-rep(0,p) 
    
    adj.X[pnof]<-1
    
    adj.Y<-list(c())
    
    adj.s<-list(c())
    
    adj.s[[1]]<-adj.X
    
    adj.Y[[1]]<-diag(p)
    
    
    
    m[[1]]<-S[[1]]%*%mlwf[[1]] # vector of betaX R (the mean of the rnormal)
    
    
    
    
    
    for(l in 1:p){
      
      for(j in 1:p){
        
        if (j>l & Sp[[1]][l,j]!=0){
          
          adj.Y[[1]][[l,j]]<-1                  # 0-constraints now is on prec. mat.
          adj.Y[[1]][[j,l]]<-adj.Y[[1]][[l,j]]
        }
      }
    }
    
    adj.s[[2]]<-adj.Y[[1]]
    
    
    for(i in 2:k){
      
      Sp[[i]]<-Sp[[1]]
      
      adj.Y[[i]]<-adj.Y[[1]]
      
      for(l in 1:p){
        
        for(j in 1:p){
          
          if (j>l & Sp[[i]][l,j]!=0){
            
            
            if (adj.X[l]!=0 | adj.X[j]!=0){ # if at leat one betaX LWF is not 0
              
              Sp[[i]][l,j]<-sample(c(0,Sp[[1]][l,j]),1) # we can put to 0 the element of the prec.
              
              Sp[[i]][j,l]<-Sp[[i]][l,j]
            }
            
            
            if (Sp[[i]][l,j]==0){
              
              adj.Y[[i]][[l,j]]<-0
              adj.Y[[i]][[j,l]]<-adj.Y[[i]][[l,j]]
            }
            
            
          }
        }
      }
      
      adj.s[[i+1]]<-adj.Y[[i]]
      
      mlwf[[i]]<- mlwf[[1]] # initialization of betaX LWF
      
      if (nof!=1){
        
        mlwf[[i]][pnof]<-diag(sample(c(-1,1),nof,replace = TRUE))%*%runif(nof,0.5,1.5)
        
        # we generate the value of betaX LWF where we do not have 0-constraints
        
        
      } else {
        
        mlwf[[i]][pnof]<-sample(c(-1,1),nof)%*%runif(nof,0.5,1.5)
        
      }
      
      
      
      m[[i]]<-solve(Sp[[i]])%*%mlwf[[i]] # vector of betaX R (the mean of the rnormal)
      
      S[[i]]<-solve(Sp[[i]])
      
      
    }
    
    spars<-0
    magn<-0
    
    for(i in 1:k){
      
      for(l in 1:p){
        
        for(j in 1:p){
          
          if (j>l){
            
            if (Sp[[i]][l,j]!=0){
              
              spars<-spars+1  
              magn<-magn+abs(Sp[[i]][l,j])
              
            } 
          }
        }
      }
    }
    
    magn<-magn/spars
    
    spars<-spars/(k*((p*(p-1))/2))
    
    
    # WE OBTAIN THE CORRELATION MATRIX 
    
    
    for (i in 1:k) {
      
      
      S[[i]]<-solve(Sp[[i]]) # from now covariance matrix 
      
      ddiag<-sqrt(diag(S[[i]]))
      
      ddiag<-diag(ddiag,p,p)
      
      
      S[[i]]<-solve(ddiag)%*%S[[i]]%*%solve(ddiag) # from now correlation matrix
      
    }
    
    
    
  } else if (constr=="covariance") {
    
    
    
    m<-list(c())
    
    spars<-c()
    
    magn<-c()
    
    m[[1]]<-rep(0,p)
    
    nof<-sample(1:p,1)  # number of betaX!=0
    
    pnof<-sample(1:p,nof) # for which nodes betaX!=0
    
    posb0<-c(1:p)[-pnof] # positions of betaX=0
    
    adj.X<-rep(0,p)
    
    adj.X[pnof]<-1
    
    adj.Y<-list(c())
    
    adj.s<-list(c())
    
    adj.s[[1]]<-adj.X
    
    adj.Y[[1]]<-diag(p)
    
    
    for(l in 1:p){
      
      for(j in 1:p){
        
        if (j>l & S[[1]][l,j]!=0){
          
          adj.Y[[1]][[l,j]]<-1
          adj.Y[[1]][[j,l]]<-adj.Y[[1]][[l,j]]
        }
      }
    }
    
    adj.s[[2]]<-adj.Y[[1]]
    
    
    for(i in 2:k){
      
      S[[i]]<-S[[1]]
      
      adj.Y[[i]]<-adj.Y[[1]]
      
      for(l in 1:p){
        
        for(j in 1:p){
          
          if (j>l & S[[i]][l,j]!=0){
            
            
            if (adj.X[l]!=0 | adj.X[j]!=0){
              
              S[[i]][l,j]<-sample(c(0,S[[1]][l,j]),1)
              
              S[[i]][j,l]<-S[[i]][l,j]
            }
            
            
            if (S[[i]][l,j]==0){
              
              adj.Y[[i]][[l,j]]<-0
              adj.Y[[i]][[j,l]]<-adj.Y[[i]][[l,j]]
            }
            
            
          }
        }
      }
      
      adj.s[[i+1]]<-adj.Y[[i]]
      
      m[[i]]<-rep(0,p)
      
      if (nof!=1){
        
        m[[i]][pnof]<-diag(sample(c(-1,1),nof,replace = TRUE))%*%runif(nof,0.5,1.5)
        
      } else {
        
        m[[i]][pnof]<-sample(c(-1,1),nof)%*%runif(nof,0.5,1.5)
        
      }
      
    }
    
    spars<-0
    magn<-0
    
    for(i in 1:k){
      
      for(l in 1:p){
        
        for(j in 1:p){
          
          if (j>l){
            
            if (S[[i]][l,j]!=0){
              
              spars<-spars+1  
              magn<-magn+abs(S[[i]][l,j])
              
            } 
          }
        }
      }
    }
    
    magn<-magn/spars
    
    spars<-spars/(k*((p*(p-1))/2))
    
  }
  
  
  
  results<-list("Sigma.s"=S,"spars"=spars,"magn"=magn,"m"=m,"adj.s"=adj.s)
  
  return(results)
  
}





# FUNCTION TO GENERATE A DATASET


gen.data.AL<-function(m,Sigma.e,N){
  
  data.s<-list(c())  
  
  for (h in 1:length(N)){ 
    
    n<-rep(N[h],k)
    
    D<-list(c()) 
    
    D[[1]]<-mvrnorm(n[1],m[[1]],Sigma.e[[1]])
    
    X<-rep(0,n[1])
    
    D[[1]]<-cbind(D[[1]],X)
    
    D[[1]]<-as.data.frame(D[[1]])
    
    for (i in 2:k){
      
      D[[i]]<-mvrnorm(n[i],m[[i]],Sigma.e[[i]])
      
      X<-rep(i-1,n[i])
      
      D[[i]]<-cbind(D[[i]],X)
      
      D[[i]]<-as.data.frame(D[[i]])
      
      
    }
    
    D1<-D[[1]]
    
    for( i in 2:k){
      
      D1<-rbind(D1,D[[i]])
      
    }
    
    D1$X<-as.factor(D1$X)
    
    data.s[[h]]<-D1
    
  }
  
  results<-list("data.s"=data.s)
  
  return(results)
}
