p20_original_methods <- c("BPUGM", "GemBag", "FGL", "GGL", "GLASSO")
p20_original_primary <- c(BPUGM = "raw", GemBag = "pip>0.5", FGL = "native_support",
                          GGL = "native_support", GLASSO = "native_support")
p20_original_plan <- function() {
  data.frame(Setting = sprintf("s%d_p20_d0p%03d", rep(1:4,each=3), rep(c(10,25,50),4)),
    Scenario = rep(1:4,each=3), P = 20L, Q = 4L, N = 50L,
    DensityLabel = rep(c("0.010","0.025","0.050"),4), Replicates = 100L,
    GraphSeed = 123L, stringsAsFactors = FALSE)
}
p20_atomic <- function(path, writer) {
  tmp <- tempfile(".partial-", tmpdir=dirname(path)); on.exit(unlink(tmp),add=TRUE)
  writer(tmp); if (!file.rename(tmp,path)) stop("Could not finalize: ",path)
  invisible(path)
}
p20_csv <- function(x,path) p20_atomic(path,function(p) utils::write.csv(x,p,row.names=FALSE))
p20_rds <- function(x,path) p20_atomic(path,function(p) saveRDS(x,p))

p20_design <- function(row, original, expected) {
  set.seed(row$GraphSeed)
  if (row$Scenario %in% c(1L,4L)) {
    raw <- original$Sigma(p=20,k=4,s=as.numeric(row$DensityLabel),pr=c(.5,.5),
                           constr="precision",vec_samp=c(-1,1,0))
  } else {
    raw <- original$Sigma.AL(p=20,k=4,s=as.numeric(row$DensityLabel),pr=c(.5,.5),constr="precision")
  }
  if (row$Scenario == 2L) {
    raw$Sigma.s[[2]] <- raw$Sigma.s[[1]]; raw$Sigma.s[[4]] <- raw$Sigma.s[[3]]
  }
  if (row$Scenario == 3L) {
    raw$Sigma.s[[2]] <- raw$Sigma.s[[3]]; raw$Sigma.s[[1]] <- raw$Sigma.s[[3]]
  }
  if (row$Scenario == 4L) for (g in 1:4) {
    raw$Sigma.s[[g]] <- raw$Sigma.s[[1]]; raw$m[[g]] <- raw$m[[1]]
  }
  # Preserve returned covariances and actual means. Do not repair/rescale the DGM.
  lapply(raw$Sigma.s,chol)
  omega <- lapply(raw$Sigma.s,solve)
  support <- lapply(omega,function(z) { b<-abs(z)>1e-8;diag(b)<-FALSE;b })
  cov_count <- sum(vapply(raw$Sigma.s,function(z) sum(z[lower.tri(z)]!=0),integer(1)))
  want <- expected$ArchivedCovariancePositives[expected$Setting==row$Setting]
  if (length(want)!=1L || cov_count!=want) stop("Original design count mismatch for ",row$Setting,
    ": got ",cov_count,"; archive requires ",paste(want,collapse=","))
  stopifnot(length(raw$m)==4L,max(abs(raw$m[[1]]))<1e-12)
  result <- raw; result$Omega.s <- omega; result$edge_support <- support
  result$realized_edge_counts <- vapply(support,function(z) sum(z[lower.tri(z)]),integer(1))
  result$realized_density <- result$realized_edge_counts/190
  result$design_status <- "uploaded_runs_original"
  result$canonical.effects <- Map(function(o,m) o %*% m,omega,raw$m)
  result$archived_covariance_count <- cov_count
  result
}

p20_data <- function(design,id,original) {
  set.seed(id)
  G <- original$gen.data(design$m,design$Sigma.s,50)
  y <- lapply(0:3,function(g) as.matrix(G[G$X==g,colnames(G)!="X"]))
  list(Replicate=id,DataSeed=id,G=G,Y_l=y,X_l=rep(list(matrix(1,50,1)),4),
       rng_after_data=get(".Random.seed",.GlobalEnv))
}

p20_score <- function(fit,method,truth,native) {
  bayes <- method %in% c("BPUGM","GemBag")
  omega <- if (bayes) fit$Omega else fit$theta
  scores <- if (bayes) lapply(fit$R,native$edge_values) else
    lapply(omega,function(z) native$edge_values(native$partial_correlation_scores(z)))
  base <- lapply(omega,function(z) abs(native$edge_values(z))>1e-8)
  rules <- if (bayes) c("raw","pip>0.5") else "native_support"
  do.call(rbind,lapply(rules,function(rule) {
    selected <- if (rule=="pip>0.5") Map(function(b,r)b & r>.5,base,scores) else base
    do.call(rbind,lapply(c(as.character(1:4),"pooled"),function(profile) {
      idx <- if(profile=="pooled") 1:4 else as.integer(profile)
      values <- native$edge_metrics(unlist(truth[idx],use.names=FALSE),
        unlist(selected[idx],use.names=FALSE),unlist(scores[idx],use.names=FALSE))
      cbind(data.frame(Method=method,Threshold=rule,Primary=rule==p20_original_primary[[method]],
        Profile=profile,stringsAsFactors=FALSE),as.data.frame(as.list(values)))
    }))
  }))
}

p20_summary <- function(status,metrics,requested=100L) {
  timing <- do.call(rbind,lapply(split(status,status$Method),function(z) {
    x <- z$Seconds[z$Status=="accepted"]
    data.frame(Method=z$Method[1],Requested=requested,Attempted=nrow(z),
      Accepted=sum(z$Status=="accepted"),Failed=sum(z$Status!="accepted"),
      MeanSeconds=if(length(x))mean(x) else NA_real_,
      MCSESeconds=if(length(x)>1)sd(x)/sqrt(length(x)) else NA_real_,
      MedianSeconds=if(length(x))median(x) else NA_real_,
      MedianSecondsAll=median(z$Seconds),IQRSecondsAll=IQR(z$Seconds))
  }))
  summary <- data.frame()
  if (!is.null(metrics) && nrow(metrics)) {
    blocks <- split(metrics,interaction(metrics$Method,metrics$Threshold,metrics$Profile,drop=TRUE))
    summary <- do.call(rbind,lapply(blocks,function(z) do.call(rbind,lapply(
      c("Accuracy","Sensitivity","Specificity","BalancedAccuracy","ROC_AUC","AveragePrecision"),function(m) {
        x <- z[[m]][is.finite(z[[m]])]
        data.frame(Method=z$Method[1],Threshold=z$Threshold[1],Primary=z$Primary[1],Profile=z$Profile[1],
          Metric=m,Mean=if(length(x))mean(x) else NA_real_,SD=if(length(x)>1)sd(x) else NA_real_,
          MCSE=if(length(x)>1)sd(x)/sqrt(length(x)) else NA_real_,Valid=length(x),Requested=requested)
      }))))
  }
  list(summary=summary,timing=timing)
}

p20_write_setting <- function(records,row,folder,full=TRUE) {
  if (!length(records)) return(invisible(NULL))
  tag <- function(x) {
    if (is.null(x) || !nrow(x)) return(data.frame())
    rownames(x)<-NULL
    cbind(row[rep(1L,nrow(x)),c("Setting","Scenario","P","Q","N","DensityLabel")],x)
  }
  status <- do.call(rbind,lapply(records,`[[`,"status"))
  p20_csv(tag(status),file.path(folder,"fit_status.csv"))
  if (!full) return(invisible(NULL))
  metrics <- do.call(rbind,lapply(records,`[[`,"metrics"))
  summaries <- p20_summary(status,metrics,row$Replicates)
  if (!is.null(metrics)) p20_csv(tag(metrics),file.path(folder,"replicate_metrics.csv"))
  if (nrow(summaries$summary)) p20_csv(tag(summaries$summary),file.path(folder,"summary.csv"))
  p20_csv(tag(summaries$timing),file.path(folder,"timing_summary.csv"))
  invisible(NULL)
}
