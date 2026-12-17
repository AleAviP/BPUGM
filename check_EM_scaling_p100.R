check_EM_scaling_p100 <- function(B = 100L, repeats = 5L,
    source_dir = "engine/Original_Tuning/repaired",
    design_file = "results/s4_p100_d0p0025/design_and_config.rds") {
  stopifnot(B >= 2, repeats >= 1, file.exists(design_file))
  d <- readRDS(design_file)$design
  p <- 100L
  stopifnot(length(d$Sigma.s)==4, length(d$m)==4,
            identical(dim(d$Sigma.s[[1]]), c(p,p)))
  U <- chol(d$Sigma.s[[1]])
  mu <- lapply(d$m, as.numeric)
  stopifnot(all(lengths(mu)==p), max(abs(mu[[1]])) < 1e-8)
  # Hold covariance fixed even if the original profiles have different weights.
  native <- new.env(parent=globalenv())
  cpp <- file.path(source_dir,"Bpugm-fun.cpp")
  Rcpp::sourceCpp(cpp,env=native)
  stopifnot(is.function(native$Bpugm))
  # Fixed values from the original grid for n_x=50, unchanged across cells.
  v <- 1/sqrt(50*log(p))
  grid <- expand.grid(q=2:4,n_x=c(25L,50L,100L))
  generate <- function(seed) {
    set.seed(seed)
    lapply(mu,function(m) sweep(matrix(rnorm(100*p),100,p) %*% U,2,m,"+"))
  }
  inputs <- function(z,q,n) {
    y <- lapply(z[seq_len(q)],function(a) a[seq_len(n),,drop=FALSE])
    beta <- lapply(y,function(a) matrix(colMeans(a),p,1))
    beta[[1]][] <- 0
    list(Y_l=y,X_l=rep(list(matrix(1,n,1)),q),Beta_ini=beta,
         Omega_ini=rep(list(diag(p)),q),n_l=rep(n,q),
         v_0=.5*v,v_1=5*v,l_0=exp(-5),l_1=5,maxiter=500L,
         p_1=.5,p_2=.5,p_3=.5,p_4=.5,tau=.5*v,tol=1e-5)
  }
  # Warm up the compiled fitter; no warm-up measurements enter the table.
  invisible(do.call(native$Bpugm, inputs(generate(90000L),4L,50L)))
  out <- file.path("results",format(Sys.time(),"em-scaling-p100-%Y%m%d-%H%M%S"))
  if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Cannot create ",out)
  capture.output(sessionInfo(),Sys.info()[c("sysname","release","machine")],
                 tools::md5sum(c(cpp,design_file)),file=file.path(out,"session.txt"))
  rows <- list()
  start <- proc.time()[["elapsed"]]
  for (b in seq_len(B)) {
    z <- generate(90000L+b)
    for (j in sample.int(nrow(grid))) {
      q <- grid$q[j]; n <- grid$n_x[j]
      args <- inputs(z,q,n)
      # Independent argument copies outside timer. Repeats improve timer precision only.
      copies <- replicate(repeats,unserialize(serialize(args,NULL)),simplify=FALSE)
      it <- rep(NA_integer_,repeats)
      status <- tryCatch({
        t0 <- proc.time()[["elapsed"]]
        for (k in seq_len(repeats)) {
          fit <- do.call(native$Bpugm,copies[[k]])
          it[k] <- fit$diagnostics$iterations
          if (!isTRUE(fit$diagnostics$converged)) stop("Not converged")
        }
        elapsed <- proc.time()[["elapsed"]]-t0
        if(length(unique(it))!=1L) stop("Inconsistent iteration counts")
        if(elapsed<=0) stop("Increase repeats: timer resolution")
        "accepted"
      },warning=function(w) conditionMessage(w),error=function(e) conditionMessage(e))
      ok <- identical(status,"accepted")
      rows[[length(rows)+1L]] <- data.frame(Replicate=b,Seed=90000L+b,q=q,n_x=n,
        Repeats=repeats,Status=status,Iterations=it[1],
        Seconds=if(ok) elapsed/repeats else NA_real_)
    }
    raw <- do.call(rbind,rows)
    write.csv(raw,file.path(out,"timings.csv"),row.names=FALSE)
    elapsed_batch <- proc.time()[["elapsed"]] - start
    message(sprintf("Dataset %d/%d | estimated minutes left: %.1f | nonaccepted: %d",
                    b,B,elapsed_batch*(B-b)/(60*b),sum(raw$Status!="accepted")))
    if (b==3L && any(raw$Status!="accepted")) {
      print(subset(raw,Status!="accepted"))
      stop("Check first three datasets before continuing. Saved in ",out)
    }
  }
  tab <- do.call(rbind,lapply(seq_len(nrow(grid)), function(j) {
    a <- raw[raw$q==grid$q[j] & raw$n_x==grid$n_x[j] & raw$Status=="accepted",]
    data.frame(grid[j,],Accepted=nrow(a),Attempted=B,
      Mean_ms=mean(a$Seconds)*1000,MCSE_ms=sd(a$Seconds)*1000/sqrt(nrow(a)),
      Mean_iterations=mean(a$Iterations),Mean_ms_per_iteration=mean(1000*a$Seconds/a$Iterations))
  }))
  write.csv(tab,file.path(out,"summary.csv"),row.names=FALSE)
  if(any(raw$Status!="accepted")) print(table(raw$Status))
  message("Saved in ",normalizePath(out))
  if(all(raw$Status=="accepted")) message(sprintf("Estimated minutes for 100 datasets at this repeat count: %.1f",elapsed_batch*100/(60*B)))
  list(summary=tab,raw=raw,directory=out)
}
