make_designs <- function(pkg="engine") {
  src <- file.path(pkg,"original",c("Freq-Pugm-fun-V1.R","Freq-Pugm-fun-Sigma-AL.R"))
  hashes <- unname(tools::md5sum(src))
  if(!identical(hashes,c("0afd50e89f6c4dbd01c0e1c788972e1d","e359f5f83a3ddb232b3bde1cdf81c110")))
    stop("Check working directory and original generator files in engine/original.")
  kind <- RNGkind()
  had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had) saved <- get(".Random.seed",envir=.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(kind))
    if(had) assign(".Random.seed",saved,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  orig <- new.env(parent=asNamespace("stats"))
  for(f in src) sys.source(f,envir=orig)
  validate <- function(d,p) {
    stopifnot(length(d$Sigma.s)==4L,length(d$m)==4L)
    for(i in 1:4) {
      S <- d$Sigma.s[[i]]
      stopifnot(all(dim(S)==c(p,p)),isSymmetric(S,tol=1e-9),all(is.finite(S)),
                max(abs(diag(S)-1))<1e-8,length(d$m[[i]])==p,all(is.finite(d$m[[i]])))
      chol(S)
    }
    stopifnot(max(abs(d$m[[1]]))<1e-10)
    om <- lapply(d$Sigma.s,solve)
    E <- lapply(om,function(x) {y<-abs(x)>1e-8;diag(y)<-FALSE;stopifnot(all(y==t(y)));y})
    if(!is.null(d$edge_support)) stopifnot(length(d$edge_support)==4L,all(mapply(function(a,b) all(a==b),E,d$edge_support)))
    keys <- vapply(E,function(e) paste(as.integer(e[lower.tri(e)]),collapse=""),"")
    counts <- vapply(E,function(e) sum(e[lower.tri(e)]),integer(1))
    list(pattern=paste(match(keys,unique(keys)),collapse=""),counts=counts,
         design=list(Sigma.s=d$Sigma.s,m=d$m,Omega.s=om,edge_support=E,
           realized_edge_counts=counts,realized_density=counts/choose(p,2),
           canonical.effects=Map(function(o,m) o%*%m,om,d$m)))
  }
  generate <- function(p,s,sc,seed) {
    orig$p <- p; orig$k <- 4L
    set.seed(seed)
    d <- if(sc %in% c(1,4)) orig$Sigma(p=p,k=4,s=s,pr=c(.5,.5),constr="precision",vec_samp=c(-1,1,0)) else
      orig$Sigma.AL(p=p,k=4,s=s,pr=c(.5,.5),constr="precision")
    if(sc==2) d$Sigma.s <- d$Sigma.s[c(1,1,3,3)]
    if(sc==3) d$Sigma.s <- d$Sigma.s[c(3,3,3,4)]
    if(sc==4) {d$Sigma.s <- rep(d$Sigma.s[1],4);d$m <- rep(d$m[1],4)}
    d
  }
  # One baseline edge allows only two supports via deletion. Keep edge counts,
  # weights and within-profile mean/covariance alignment by permuting coordinates
  # within the selected node set. Profiles numbered 0,1,2,3 in the paper.
  relocate <- function(d) {
    ij <- which(upper.tri(d$Sigma.s[[1]]) & abs(d$Sigma.s[[1]])>1e-8,arr.ind=TRUE)
    eligible <- which(d$adj.s[[1]]!=0)
    stopifnot(nrow(ij)==1L,all(as.integer(ij)==c(28,46)),all(c(28,1,2)%in%eligible))
    for(g in c(2L,4L)) {
      j <- if(g==2L) 1L else 2L
      perm <- 1:50; perm[c(28,j)] <- c(j,28L)
      d$Sigma.s[[g]] <- d$Sigma.s[[g]][perm,perm]
      d$m[[g]] <- matrix(as.numeric(d$m[[g]])[perm],ncol=1)
    }
    d
  }

  plan <- read.csv("settings.csv",colClasses=c(DensityLabel="character",Target="character"),stringsAsFactors=FALSE)
  stopifnot(nrow(plan)==36L,!anyDuplicated(plan$Setting))
  designs <- setNames(lapply(seq_len(nrow(plan)),function(i) {
    z <- plan[i,]
    raw <- generate(z$P,as.numeric(z$DensityLabel),z$Scenario,z$GraphSeed)
    if(z$Setting=="s1_p50_d0p001") raw <- relocate(raw)
    d <- validate(raw,z$P)
    if(d$pattern!=z$Target || sum(d$counts)!=z$Edges) stop("Graph mismatch: ",z$Setting)
    d$design
  }),plan$Setting)
  list(plan=plan,designs=designs)
}

run_setting <- function(setting="s1_p20_d0p010",pilot=TRUE,package_dir="engine") {
  bundle <- make_designs(package_dir)
  stopifnot(length(setting)==1L,setting %in% bundle$plan$Setting,is.logical(pilot),length(pilot)==1L,!is.na(pilot))
  plan <- bundle$plan[bundle$plan$Setting==setting,]
  designs <- bundle$designs
  plan$First <- 1L
  plan$Last <- plan$Replicates <- 100L
  worker <- setting
  output_dir <- file.path("results",setting)
  digest <- unname(tools::md5sum(c("settings.csv","simulate.R")))
  required <- c("Rcpp", "RcppArmadillo", "MASS", "plyr", "JGL", "igraph", "glasso", "psych")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
  if(length(missing)) stop("Install: ", paste(missing, collapse=", "))
  package_dir <- normalizePath(package_dir, mustWork=TRUE)
  receipt <- read.csv(file.path(package_dir, "SOURCE_MD5.csv"), stringsAsFactors=FALSE)
  actual <- unname(tools::md5sum(file.path(package_dir, receipt$File)))
  if(anyNA(actual) || !identical(actual, receipt$MD5)) stop("engine source files changed.")

  code <- new.env(parent=asNamespace("stats"))
  for(f in c("batch_core.R", "zip_comparators.R",
      "Original_Tuning/original_tuning.R", "Original_Tuning/test_original_tuning.R",
      "reuse_completed.R", "test_tie_repair.R"))
    sys.source(file.path(package_dir, f), envir=code)
  code$test_tie_repair()

  setting_ids <- if(pilot) plan$Setting[1] else plan$Setting
  methods <- code$p20_original_methods
  offsets <- c(BPUGM=1L, GemBag=2L, FGL=3L, GGL=4L, GLASSO=6L)
  grids <- lapply(plan$P,function(p) code$zip_tuning_grid(50,p))
  lasso <- seq(0,1,by=.1)

  old_kind <- RNGkind(); had_seed <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",.GlobalEnv)
  on.exit({do.call(RNGkind,as.list(old_kind));
    if(had_seed) assign(".Random.seed",old_seed,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(list=".Random.seed",envir=.GlobalEnv)},add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  original <- new.env(parent=asNamespace("stats")); original$mvrnorm <- MASS::mvrnorm
  for(f in c("Freq-Pugm-fun-V1.R","Freq-Pugm-fun-Sigma-AL.R","BIC_GemBag.R"))
    sys.source(file.path(package_dir,"original",f),envir=original)
  original$p <- plan$P[1]; original$k <- 4L

  # Separate output and source/software guards make resume explicit and reproducible.
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  output_dir <- normalizePath(output_dir,mustWork=TRUE)
  lock <- file.path(output_dir,".run-lock")
  if(!dir.create(lock,showWarnings=FALSE)) stop("Run lock exists: ",lock,
    ". Check whether the prior run is still active; do not start a second copy.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  writeLines(as.character(Sys.getpid()),file.path(lock,"pid.txt"))
  config <- list(Protocol="revision-v1",Worker=worker,DesignMD5=digest, SourceMD5=receipt, Plan=plan,
    RunnerBody=paste(deparse(body(sys.function())),collapse="\n"),
    R=R.version.string, Packages=setNames(vapply(required,function(p)
      as.character(utils::packageVersion(p)),character(1)),required),
    RNG=RNGkind(), BLAS=extSoftVersion()[c("BLAS","LAPACK")],
    Threads=Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS")),
    Grid=grids, Lasso=lasso, Methods=methods, Primary=code$p20_original_primary,
    Initialization="p20_repair_profile_means_zero_reference_identity_precision", Maxiter=500L,
    SupportTolerance=1e-8, TieSelection="legacy_if_minimum_else_first_matrix_minimum")
  cfg_path <- file.path(output_dir,"run_config.rds")
  if(file.exists(cfg_path)) {
    if(!identical(readRDS(cfg_path),config)) stop("Code/software/configuration changed; use a new output directory.")
  } else {
    if(length(setdiff(list.files(output_dir,all.files=TRUE,no..=TRUE),c(".run-lock",".DS_Store"))))
      stop("Output folder contains files without a matching configuration.")
    code$p20_rds(config,cfg_path)
  }
  code$p20_csv(plan,file.path(output_dir,"manifest.csv"))
  writeLines(capture.output(utils::sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
  progress <- function(txt) {
    message(txt)
    cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),txt,"\n",
      file=file.path(output_dir,"progress.txt"),append=TRUE)
  }
  native <- code$load_original_tuning(file.path(package_dir,"Original_Tuning"))
  gem <- new.env(parent=asNamespace("stats"))
  Rcpp::sourceCpp(file.path(package_dir,"runtime/GemBag-fun.cpp"),env=gem,rebuild=TRUE)
  native$GemBag <- gem$GemBag
  for(f in c("jgl_checked.R","glasso_independent.R","ranking_metrics.R"))
    sys.source(file.path(package_dir,"runtime",f),envir=native)
  code$install_zip_comparators(native,original)
  code$test_original_tuning(native)
  code$test_zip_comparators(native,original,package_dir)
  fixtures <- new.env(parent=asNamespace("stats"))
  sys.source(file.path(package_dir,"Original_Tuning/repaired/reference_tests.R"),envir=fixtures)
  code$p20_csv(fixtures$run_shared_fit_tests(native)$rows,file.path(output_dir,"native_preflight.csv"))
  progress("PASS: repaired native fits and original tuning checks")

  for(setting in setting_ids) {
    ix <- match(setting,plan$Setting)
    row <- plan[ix,,drop=FALSE]; design <- designs[[setting]]
    p <- as.integer(row$P); original$p <- p; grid <- grids[[ix]]
    ids <- if(pilot) row$First else row$First:row$Last
    progress(paste("Worker",worker,setting,"assigned",min(ids),"to",max(ids)))
    folder <- output_dir
    design_path <- file.path(folder,"design_and_config.rds")
    saved_design <- list(design=design,config=c(as.list(row),list(provenance=config)))
    if(file.exists(design_path)) {
      if(!identical(readRDS(design_path),saved_design)) stop("Saved design/configuration changed: ",setting)
    } else code$p20_rds(saved_design,design_path)
    code$p20_csv(data.frame(Profile=1:4,PrecisionEdges=design$realized_edge_counts,
      RealizedDensity=design$realized_density),file.path(folder,"realized_truth.csv"))
    records <- list()
    for(id in row$First:row$Last) for(method in methods) {
      path <- file.path(folder,sprintf("rep-%03d-%s.rds",id,method))
      if(file.exists(path)) {
        z <- readRDS(path); data_path <- file.path(folder,sprintf("rep-%03d-data.rds",id))
        if(!identical(z$Setting,setting) || z$Replicate!=id || z$Method!=method ||
          !file.exists(data_path) || !identical(z$DataMD5,unname(tools::md5sum(data_path))))
          stop("Checkpoint identity/data mismatch: ",path)
        records[[paste(id,method)]] <- z[c("status","metrics")]
        rm(z)
      }
    }
    if(any(vapply(records,function(r) r$status$Replicate==row$First && r$status$Status!="accepted",logical(1))))
      stop("Saved first-replicate failure: inspect ",folder)
    truth <- lapply(design$edge_support,native$edge_values)
    for(id in ids) {
      # Generates data with seed id, exactly as the archived simulation driver.
      fresh <- code$p20_data(design,id,original)
      stopifnot(all(vapply(fresh$Y_l,function(y) identical(dim(y),c(50L,p)),logical(1))))
      data_path <- file.path(folder,sprintf("rep-%03d-data.rds",id))
      if(file.exists(data_path)) {
        if(!identical(readRDS(data_path),fresh)) stop("Saved data do not reproduce: ",data_path)
      } else code$p20_rds(fresh,data_path)
      md5 <- unname(tools::md5sum(data_path)); y <- fresh$Y_l; x <- fresh$X_l
      beta <- lapply(y,function(z) matrix(colMeans(z),p,1)); beta[[1]][] <- 0
      fitters <- list(
        BPUGM=function() native$Tune_Bpugm(y,x,beta,rep(list(diag(p)),4),rep(50,4),
          grid$v0,grid$v1,grid$l0,grid$l1,.5,.5,.5,.5,maxiter=500L),
        GemBag=function() native$Tune_GemBag(grid$v0,grid$v1,lapply(y,stats::cov),rep(50,4),500L,.5,.5),
        FGL=function() native$Tune_fgl(y,lasso), GGL=function() native$Tune_ggl(y,lasso),
        GLASSO=function() native$Tune_independent_glasso(y,lasso))
      for(method in methods) {
        key <- paste(id,method)
        if(!is.null(records[[key]])) next
        progress(paste(setting,"replicate",id,"/ 100:",method))
        seed <- 100000L+100L*id+offsets[[method]]; set.seed(seed)
        started <- proc.time()[["elapsed"]]
        result <- native$capture_candidate(fitters[[method]])
        seconds <- proc.time()[["elapsed"]]-started
        notes <- c(result$error,result$warnings); notes <- notes[nzchar(notes)]
        metrics <- NULL
        if(!length(notes)) {
          check <- native$capture_candidate(function() {
            native$assert_stable_fit(result$value$fit)
            if(!is.null(result$value$selected_is_grid_minimum) &&
              !isTRUE(result$value$selected_is_grid_minimum)) stop("Selected candidate is not a grid minimum")
            code$p20_score(result$value$fit,method,truth,native)
          })
          notes <- c(check$error,check$warnings); notes <- notes[nzchar(notes)]
          if(!length(notes)) metrics <- cbind(data.frame(Replicate=id,DataSeed=id),check$value)
        }
        tab <- if(!is.null(result$value$vals)) result$value$vals else result$candidates
        count <- function(label) if(is.null(tab)) NA_integer_ else sum(tab$Status==label)
        status <- data.frame(Replicate=id,DataSeed=id,MethodSeed=seed,Method=method,
          Status=if(length(notes)) "failed" else "accepted",Seconds=seconds,
          AcceptedCandidates=count("accepted"),RejectedCandidates=count("rejected"),ExcludedCandidates=count("excluded"),
          TuningProtocol=if(method=="GLASSO") "independent_profile_AIC" else "uploaded_zip_original",
          FitOrigin="new_fit",Message=paste(notes,collapse=" | "),stringsAsFactors=FALSE)
        record <- list(Setting=setting,Replicate=id,Method=method,DataMD5=md5,
          result=result,status=status,metrics=metrics)
        if(!is.null(tab)) code$p20_csv(tab,file.path(folder,sprintf("rep-%03d-%s-candidates.csv",id,method)))
        code$p20_rds(record,file.path(folder,sprintf("rep-%03d-%s.rds",id,method)))
        records[[key]] <- record[c("status","metrics")]
        rm(record,result)
        code$p20_write_setting(records,row,folder,full=FALSE)
        progress(paste(method,status$Status,"in",round(seconds,2),"seconds"))
        if(status$Status!="accepted") {
          code$p20_write_setting(records,row,folder)
          progress(paste("Inspect:",status$Message))
          if(pilot || id==row$First) stop("First replicate failure saved. Inspect before continuing.")
        }
      }
      code$p20_write_setting(records,row,folder)
      invisible(gc())
    }
    code$p20_write_setting(records,row,folder)
  }
  progress("Requested run finished. Inspect fit_status.csv; failed fits are retained, not silently retried.")
  invisible(output_dir)
}

