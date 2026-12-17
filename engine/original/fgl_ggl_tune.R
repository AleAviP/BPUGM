Tune_fgl = function(GnoX,grid){
  fgl.AIC.grid = do.call("rbind",plyr::llply(.data = 1:length(grid), .fun = function(i){
    print(i)
    do.call("c",plyr::llply(.data = 1:length(grid), .fun = function(j){
      fgl.results = JGL(Y=GnoX,penalty="fused",lambda1=grid[i],lambda2=grid[j],return.whole.theta=TRUE)
      #### Getting the edges
      fgl.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
        edges(fgl.results$theta[[j]])
      }, .parallel = FALSE))
      #### AIC
      S.k = plyr::llply(.data = 1:k, .fun = function(j){
        t(GnoX[[j]])%*%t(t(GnoX[[j]]))
      }, .parallel = FALSE)
      
      fgl.AIC = do.call("sum",plyr::llply(.data = 1:k, .fun = function(j){
        psych::tr(S.k[[j]]%*%fgl.results$theta[[j]])-
          nrow(GnoX[[j]])*log(det(fgl.results$theta[[j]]))+
          2*sum(fgl.edges[,j]!=0)
      }, .parallel = FALSE))
      return(fgl.AIC)
    }, .parallel = FALSE))
  }, .parallel = FALSE))
  idx = which(fgl.AIC.grid == min(fgl.AIC.grid, na.rm = T), arr.ind = TRUE)
  return(list(lambda1=grid[idx[1]],
              lambda2=grid[idx[2]]))
}

Tune_ggl = function(GnoX,grid){
  ggl.AIC.grid = do.call("rbind",plyr::llply(.data = 1:length(grid), .fun = function(i){
    print(i)
    do.call("c",plyr::llply(.data = 1:length(grid), .fun = function(j){
      ggl.results = JGL(Y=GnoX,penalty="group",lambda1=grid[i],lambda2=grid[j],return.whole.theta=TRUE)
      
      #### Getting the edges
      ggl.edges = do.call("cbind",plyr::llply(.data = 1:k, .fun = function(j){
        edges(ggl.results$theta[[j]])
      }, .parallel = FALSE))
      
      #### AIC
      S.k = plyr::llply(.data = 1:k, .fun = function(j){
        t(GnoX[[j]])%*%t(t(GnoX[[j]]))
      }, .parallel = FALSE)
      
      ggl.AIC = do.call("sum",plyr::llply(.data = 1:k, .fun = function(j){
        psych::tr(S.k[[j]]%*%ggl.results$theta[[j]])-
          nrow(GnoX[[j]])*log(det(ggl.results$theta[[j]]))+
          2*sum(ggl.edges[,j]!=0)
      }, .parallel = FALSE))
      
      return(ggl.AIC)
    }, .parallel = FALSE))
  }, .parallel = FALSE))
  
  idx = which(ggl.AIC.grid == min(ggl.AIC.grid, na.rm = T), arr.ind = TRUE)
  return(list(lambda1=grid[idx[1]],
              lambda2=grid[idx[2]]))
}
