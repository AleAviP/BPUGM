# Base-R regression tests run automatically before any statistical fitting.
test_tie_repair <- function() {
  # which(..., arr.ind=TRUE) has rows (2,1) and (3,1). Flat indexing gives
  # (2,3), which is not a minimizer. Rectangular grids exercise bounds too.
  bad <- matrix(9,3,3); bad[2:3,1] <- 1
  answer <- zip_minimum_pair(bad)
  stopifnot(identical(answer$index,c(2L,1L)),isTRUE(answer$repaired))
  rectangular <- bad[,1:2]
  stopifnot(identical(zip_minimum_pair(rectangular)$index,c(2L,1L)))
  unique <- matrix(c(9,8,7,1),2,2)
  stopifnot(identical(zip_minimum_pair(unique)$index,c(2L,2L)),
            !zip_minimum_pair(unique)$repaired)
  # Preserve a valid historical choice even if a different tied minimum is first.
  equal <- matrix(1,2,2)
  stopifnot(identical(zip_minimum_pair(equal)$index,c(1L,2L)),
            !zip_minimum_pair(equal)$repaired)
  stopifnot(inherits(tryCatch(zip_minimum_pair(matrix(Inf,2,2)),error=identity),"error"))

  root <- tempfile("p20-tie-regression-");dir.create(root)
  on.exit(unlink(root,recursive=TRUE),add=TRUE)
  old <- file.path(root,"old");dir.create(old)
  row <- p20_original_plan()[1,,drop=FALSE]
  source <- file.path(old,row$Setting);dir.create(source)
  target <- file.path(root,"new");dir.create(target)
  old_config <- list(Protocol="test fixture")
  saveRDS(old_config,file.path(old,"run_config.rds"))
  reuse <- list(Path=old,RunConfigMD5=unname(tools::md5sum(file.path(old,"run_config.rds"))))
  config <- list(Setting=row$Setting,provenance=old_config)
  design <- list(test=TRUE)
  saveRDS(list(config=config,design=design),file.path(source,"design_and_config.rds"))
  saveRDS(list(test_data=1),file.path(source,"rep-001-data.rds"))
  data_hash <- unname(tools::md5sum(file.path(source,"rep-001-data.rds")))
  values <- matrix(c(1,4,2,3),2)
  tab <- expand.grid(RowIndex=1:2,ColumnIndex=1:2)
  tab$Criterion <- as.vector(values);tab$Status <- "accepted";tab$Seconds <- .1
  tab$Selected <- seq_len(nrow(tab))==1L
  good <- list(Setting=row$Setting,Replicate=1L,Method="FGL",DataMD5=data_hash,
    status=data.frame(Replicate=1L,DataSeed=1L,MethodSeed=100103L,Method="FGL",
      Status="accepted",Seconds=2,FitOrigin="new_fit",Message="",stringsAsFactors=FALSE),
    result=list(value=list(vals=tab,original_vals=values,
      fit=list(diagnostics=list(converged=TRUE)))),metrics=data.frame(Accuracy=.9))
  p20_assert_reusable_minimum(good)
  wrong <- good;wrong$result$value$vals$Selected <- seq_len(nrow(tab))==2L
  stopifnot(inherits(tryCatch(p20_assert_reusable_minimum(wrong),error=identity),"error"))
  tie <- good;tie$Method <- tie$status$Method <- "GGL";tie$status$Status <- "failed"
  tie$status$Message <- "Original ZIP tie-selection expression chose a non-minimum; inspect the saved grid"
  tie$result <- list(value=NULL,candidates=tab);tie$metrics <- NULL
  other <- tie;other$Method <- other$status$Method <- "BPUGM"
  other$status$Message <- "Fit has not met the declared parameter-stability tolerance"
  for(z in list(good,tie,other))saveRDS(z,file.path(source,sprintf("rep-001-%s.rds",z$Method)))
  original_paths <- list.files(old,recursive=TRUE,full.names=TRUE)
  original_hashes <- tools::md5sum(original_paths)
  audit <- suppressMessages(p20_import_setting(reuse,row,config,design,target))
  stopifnot(sum(audit$Decision=="reuse_valid_minimum")==1L,
            sum(audit$Decision=="rerun_tie_failure")==1L,
            sum(audit$Decision=="retain_other_failure")==1L,
            file.exists(file.path(target,"rep-001-FGL.rds")),
            !file.exists(file.path(target,"rep-001-GGL.rds")),
            file.exists(file.path(target,"rep-001-BPUGM.rds")),
            length(list.files(file.path(target,"prior_attempts")))==3L,
            identical(tools::md5sum(original_paths),original_hashes))
  reused <- readRDS(file.path(target,"rep-001-FGL.rds"))
  stopifnot(identical(reused$result,good$result),identical(reused$metrics,good$metrics),
            identical(reused$status$Seconds,good$status$Seconds),
            identical(reused$status$FitOrigin,"reused_after_tie_audit"))
  # Once migration completes, a resumed run must not overwrite newly repaired fits.
  repaired <- good;repaired$Method <- "GGL"
  saveRDS(repaired,file.path(target,"rep-001-GGL.rds"))
  before <- tools::md5sum(list.files(target,recursive=TRUE,full.names=TRUE))
  suppressMessages(p20_import_setting(reuse,row,config,design,target))
  stopifnot(identical(before,tools::md5sum(names(before))))
  message("PASS: tied-minimum indexing, preservation of valid selections, selective reuse and resume")
  invisible(TRUE)
}
