# Import a compatible completed run into a new directory. Never edit the source.
p20_reuse_provenance <- function(reuse_dir, output_dir, provenance, package_dir) {
  reuse_dir <- normalizePath(reuse_dir, mustWork=TRUE)
  if (identical(reuse_dir, output_dir)) stop("Reuse source and destination must differ")
  if (dir.exists(file.path(reuse_dir,".run-lock")))
    stop("The original run has a lock. Finish that run before importing it.")
  config_path <- file.path(reuse_dir,"run_config.rds")
  old <- readRDS(config_path)
  expected <- read.csv(file.path(package_dir,"LEGACY_SOURCE_MD5.csv"),stringsAsFactors=FALSE)
  if (!identical(old$Protocol,"p20-original-zip-v1") || !identical(old$SourceMD5,expected))
    stop("Reuse requires the unchanged original p20 batch package and protocol")
  fields <- c("R","Packages","RNG","BLAS","Threads","PilotMD5")
  for (field in fields) if (!identical(old[[field]],provenance[[field]]))
    stop("Reuse configuration differs in ",field,"; keep the same software and pilot")
  list(Path=reuse_dir,RunConfigMD5=unname(tools::md5sum(config_path)))
}

p20_assert_reusable_minimum <- function(record) {
  value <- record$result$value; tab <- value$vals
  if (!isTRUE(value$fit$diagnostics$converged) || is.null(record$metrics) ||
      !nrow(record$metrics) || !is.data.frame(tab) || !"Selected" %in% names(tab))
    stop("An accepted checkpoint lacks fit/selection diagnostics")
  if (record$Method == "GLASSO") {
    if (!setequal(tab$Profile,1:4)) stop("Incomplete GLASSO candidate profiles")
    for (g in 1:4) {
      block <- tab[tab$Profile==g,,drop=FALSE]
      chosen <- which(block$Selected %in% TRUE)
      if (length(chosen)!=1L || block$Status[chosen]!="accepted" ||
          !is.finite(block$Criterion[chosen]) || block$Criterion[chosen]!=min(block$Criterion))
        stop("Saved GLASSO selection is not a finite profile minimum")
    }
    return(invisible(TRUE))
  }
  chosen <- which(tab$Selected %in% TRUE)
  if (length(chosen)!=1L || tab$Status[chosen]!="accepted" ||
      !is.finite(tab$Criterion[chosen]) || tab$Criterion[chosen]!=min(tab$Criterion))
    stop("Saved selection is not a finite grid minimum")
  if (record$Method == "BPUGM") {
    minima <- vapply(value$original_vals,min,numeric(1))
    l <- max(which(minima==min(minima)))
    pair <- zip_minimum_pair(value$original_vals[[l]])$index
    same <- tab$L0Index[chosen]==l && tab$V0Index[chosen]==pair[1] && tab$V1Index[chosen]==pair[2]
  } else {
    pair <- zip_minimum_pair(value$original_vals)$index
    same <- tab$RowIndex[chosen]==pair[1] && tab$ColumnIndex[chosen]==pair[2]
  }
  if (!isTRUE(same)) stop("The repaired tie rule would change an accepted selection")
  invisible(TRUE)
}

p20_is_tie_failure <- function(record) {
  if (!identical(record$status$Status,"failed")) return(FALSE)
  message_text <- record$status$Message
  isTRUE(grepl("^(Original ZIP tie-selection expression chose (a non-minimum|an invalid candidate)|The uploaded tie-selection rule chose an invalid candidate)",
               message_text))
}

p20_copy_verified <- function(from,to) {
  hash <- unname(tools::md5sum(from))
  if (anyNA(hash)) stop("Cannot read reuse source: ",from)
  if (file.exists(to)) {
    if (!identical(hash,unname(tools::md5sum(to)))) stop("Conflicting imported file: ",to)
  } else p20_atomic(to,function(tmp) {
    if (!file.copy(from,tmp,overwrite=FALSE)) stop("Could not copy ",from)
    if (!identical(hash,unname(tools::md5sum(tmp)))) stop("Copy checksum mismatch")
  })
  invisible(hash)
}

p20_import_setting <- function(reuse, row, cfg, design, folder) {
  marker <- file.path(folder,"import_receipt.rds")
  if (file.exists(marker)) {
    if (!identical(readRDS(marker)$ReuseSource,reuse)) stop("Import source changed")
    return(invisible(NULL))
  }
  source <- file.path(reuse$Path,row$Setting)
  saved_path <- file.path(source,"design_and_config.rds")
  if (!dir.exists(source)) return(invisible(NULL))
  saved <- readRDS(saved_path)
  fields <- setdiff(names(cfg),"provenance")
  if (!identical(saved$config[fields],cfg[fields]) || !identical(saved$design,design))
    stop("Original design/settings differ for ",row$Setting)
  root_config <- readRDS(file.path(reuse$Path,"run_config.rds"))
  if (!identical(saved$config$provenance,root_config)) stop("Source setting has inconsistent provenance")
  paths <- list.files(source,pattern="^rep-[0-9]{3}-(BPUGM|GemBag|FGL|GGL|GLASSO)\\.rds$",full.names=TRUE)
  if (!length(paths)) return(invisible(NULL))
  # Validate every record before copying any result from this setting.
  audit <- vector("list",length(paths))
  for (i in seq_along(paths)) {
    z <- readRDS(paths[i]); id <- z$Replicate; method <- z$Method
    if (!identical(z$Setting,row$Setting) || !id %in% 1:100 || !method %in% p20_original_methods ||
        basename(paths[i])!=sprintf("rep-%03d-%s.rds",id,method) ||
        nrow(z$status)!=1L || z$status$Replicate!=id || z$status$Method!=method)
      stop("Malformed source checkpoint: ",paths[i])
    data_path <- file.path(source,sprintf("rep-%03d-data.rds",id))
    if (!file.exists(data_path) || !identical(z$DataMD5,unname(tools::md5sum(data_path))))
      stop("Source checkpoint data checksum mismatch: ",paths[i])
    if (z$status$Status=="accepted") p20_assert_reusable_minimum(z)
    else if (z$status$Status!="failed") stop("Unexpected source fit status")
    retry <- p20_is_tie_failure(z)
    if (retry) {
      tab <- if (!is.null(z$result$value$vals)) z$result$value$vals else z$result$candidates
      if (!is.data.frame(tab) || !any(tab$Status=="accepted" & is.finite(tab$Criterion)))
        stop("Tie failure has no saved finite candidate")
    }
    audit[[i]] <- data.frame(Setting=row$Setting,Replicate=id,Method=method,
      PreviousStatus=z$status$Status,PreviousSeconds=z$status$Seconds,
      Decision=if(retry)"rerun_tie_failure" else if(z$status$Status=="accepted")
        "reuse_valid_minimum" else "retain_other_failure",
      SourceCheckpointMD5=unname(tools::md5sum(paths[i])),stringsAsFactors=FALSE)
  }
  audit <- do.call(rbind,audit)
  if (anyDuplicated(audit[c("Replicate","Method")])) stop("Duplicate source checkpoints")
  archive <- file.path(folder,"prior_attempts");dir.create(archive,showWarnings=FALSE)
  for (i in seq_along(paths)) {
    z <- readRDS(paths[i]); id <- z$Replicate
    data_name <- sprintf("rep-%03d-data.rds",id)
    p20_copy_verified(file.path(source,data_name),file.path(folder,data_name))
    p20_copy_verified(paths[i],file.path(archive,basename(paths[i])))
    if (audit$Decision[i]=="rerun_tie_failure") next
    z$status$FitOrigin <- if(z$status$Status=="accepted")"reused_after_tie_audit" else "retained_prior_failure"
    z$Reuse <- list(SourceCheckpointMD5=audit$SourceCheckpointMD5[i],ReuseSource=reuse,
      SelectionAudit=audit$Decision[i],TieSelectionRule="legacy_if_minimum_else_first_matrix_minimum")
    destination <- file.path(folder,basename(paths[i]))
    if (file.exists(destination)) {
      if (!identical(readRDS(destination),z)) stop("Imported checkpoint conflict: ",destination)
    } else p20_rds(z,destination)
    tab <- if (!is.null(z$result$value$vals)) z$result$value$vals else z$result$candidates
    if (!is.null(tab)) p20_csv(tab,file.path(folder,sprintf("rep-%03d-%s-candidates.csv",id,z$Method)))
  }
  p20_csv(audit,file.path(folder,"reuse_audit.csv"))
  p20_rds(list(ReuseSource=reuse,Audit=audit),marker)
  message(row$Setting,": reused ",sum(audit$Decision=="reuse_valid_minimum"),
          " accepted fits; queued ",sum(audit$Decision=="rerun_tie_failure")," tie repairs")
  invisible(audit)
}
