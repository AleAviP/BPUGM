# Original BPUGM tuning from the uploaded ZIPs, using the repaired native fitter.
# No work runs until load_original_tuning() or run_original_tuning() is called.

# Retain an archived selection if it really is a minimum. Otherwise take a
# complete row of the index matrix, in R's deterministic column-major order.
zip_minimum_pair <- function(values) {
  if (!is.matrix(values) || !any(is.finite(values))) stop("No finite tuning minimum")
  best <- min(values[is.finite(values)])
  locations <- which(is.finite(values) & values == best, arr.ind = TRUE)
  legacy <- as.integer(locations[1:2])
  valid <- length(legacy) == 2L && all(legacy >= 1L) &&
    legacy[1] <= nrow(values) && legacy[2] <= ncol(values) &&
    is.finite(values[legacy[1],legacy[2]]) && values[legacy[1],legacy[2]] == best
  chosen <- if (valid) legacy else as.integer(locations[1L, ])
  list(index = chosen, repaired = !valid, minimum = best,
       rule = "legacy_if_minimum_else_first_matrix_minimum")
}

zip_tuning_grid <- function(n, p) {
  stopifnot(length(n) == 1L, length(p) == 1L, n > 1, p > 1)
  list(v0 = c(.25, .5, .75, 1) * sqrt(1/n/log(p)),
       v1 = c(2.5, 5, 7.5, 10) * sqrt(1/n/log(p)),
       l0 = exp(seq(-10, -1, length.out = 10)), l1 = 5)
}

zip_build_tuner <- function(native, original) {
  force(native); force(original)
  function(Y_l, X_l, Beta_ini, Omega_ini, n_l, v0_l, v1_l, l0_l, l_1,
           p_1, p_2, p_3, p_4, maxiter = 500L,
           decision_rule = "precision", threshold = .5, support_tol = 1e-8,
           fit_control = list(tol = 1e-5, inner_tol = 1e-6, mstep_max_sweeps = 100L),
           candidate_callback = NULL) {
    # These compatibility arguments do not change the archived scoring rule.
    if (!identical(decision_rule, "precision") || threshold != .5 || support_tol != 1e-8)
      stop("ZIP tuning uses its original scoring rule; retain the default compatibility arguments.")
    if (!length(v0_l) || !length(v1_l) || !length(l0_l)) stop("Empty tuning grid.")
    if (length(fit_control) && (is.null(names(fit_control)) ||
        any(!names(fit_control) %in% c("tol", "inner_tol", "mstep_max_sweeps"))))
      stop("Unrecognized fit_control argument.")
    # Original nesting: l0 outermost, v0 rows, v1 columns.
    BIC <- lapply(l0_l, function(x) matrix(Inf, length(v0_l), length(v1_l)))
    rows <- fits <- list()
    copy <- function(x) unserialize(serialize(x, NULL))
    for (k in seq_along(l0_l)) for (i in seq_along(v0_l)) for (j in seq_along(v1_l)) {
      started <- proc.time()[["elapsed"]]
      result <- native$capture_candidate(function() {
        args <- list(Y_l = copy(Y_l), X_l = copy(X_l), Beta_ini = copy(Beta_ini),
          Omega_ini = copy(Omega_ini), n_l = n_l, v_0 = v0_l[i], v_1 = v1_l[j],
          l_0 = l0_l[k], l_1 = l_1, tau = v0_l[i], p_1 = p_1, p_2 = p_2,
          p_3 = p_3, p_4 = p_4, maxiter = maxiter)
        fit <- do.call(native$Bpugm, c(args, fit_control))
        native$assert_stable_fit(fit)
        # Exactly the original residual-covariance call, including centering and n-1.
        S_l <- lapply(seq_along(n_l), function(g)
          native$cov_Y(native$Y_hat(Y_l[[g]], X_l[[g]], fit$Beta[[g]])))
        value <- original$BIC_Bpugm(fit$Omega, S_l, fit$R, fit$Theta, n_l)
        if (length(value) != 1L || !is.finite(value)) stop("Original ZIP criterion is nonfinite.")
        list(fit = fit, criterion = value)
      })
      accepted <- !nzchar(result$error) && !length(result$warnings)
      if (accepted) BIC[[k]][i,j] <- result$value$criterion
      a <- length(rows) + 1L
      fits[a] <- list(if (accepted) result$value$fit else NULL)
      rows[[a]] <- data.frame(v0 = v0_l[i], v1 = v1_l[j], l0 = l0_l[k],
        V0Index = i, V1Index = j, L0Index = k, Criterion = BIC[[k]][i,j],
        Status = if (accepted) "accepted" else "rejected",
        Message = paste(c(result$error, result$warnings)[nzchar(c(result$error, result$warnings))], collapse = "; "),
        Iterations = if (accepted) result$value$fit$diagnostics$iterations else NA_integer_,
        Seconds = proc.time()[["elapsed"]] - started, stringsAsFactors = FALSE)
      if (!is.null(candidate_callback)) candidate_callback(do.call(rbind, rows))
    }
    candidates <- do.call(rbind, rows)
    failure <- function(message) stop(structure(list(message = message, call = NULL,
      candidates = candidates), class = c("tuning_failure", "error", "condition")))
    if (all(!is.finite(candidates$Criterion))) failure("No valid original-ZIP BPUGM tuning candidate.")
    # Preserve the uploaded l0 tie preference; repair only an invalid 2-D index.
    ind_l = max(c(1:length(l0_l))[unlist(lapply(BIC,min))==min(unlist(lapply(BIC,min)))])
    selection <- zip_minimum_pair(BIC[[ind_l]])
    idx <- selection$index
    selected <- which(candidates$L0Index == ind_l & candidates$V0Index == idx[1] &
                      candidates$V1Index == idx[2])
    if (length(selected) != 1L || candidates$Status[selected] != "accepted")
      failure("The uploaded tie-selection rule chose an invalid candidate; inspect the saved grid.")
    candidates$Selected <- seq_len(nrow(candidates)) == selected
    value <- BIC[[ind_l]][idx[1], idx[2]]
    # The original simulation driver makes a separate final fit at the selected tuple.
    refit_started <- proc.time()[["elapsed"]]
    final <- native$capture_candidate(function() {
      args <- list(Y_l = copy(Y_l), X_l = copy(X_l), Beta_ini = copy(Beta_ini),
        Omega_ini = copy(Omega_ini), n_l = n_l, v_0 = v0_l[idx[1]], v_1 = v1_l[idx[2]],
        l_0 = l0_l[ind_l], l_1 = l_1, tau = v0_l[idx[1]], p_1 = p_1, p_2 = p_2,
        p_3 = p_3, p_4 = p_4, maxiter = maxiter)
      fit <- do.call(native$Bpugm, c(args, fit_control))
      native$assert_stable_fit(fit)
      if (!isTRUE(all.equal(fit$Omega, fits[[selected]]$Omega, tolerance = 1e-8,
                            check.attributes = FALSE))) stop("Final refit differs from its selected candidate.")
      fit
    })
    if (nzchar(final$error) || length(final$warnings))
      failure(paste("Original-tuning final refit failed:", paste(c(final$error, final$warnings), collapse = "; ")))
    list(l0 = l0_l[ind_l], v0 = v0_l[idx[1]], v1 = v1_l[idx[2]], val = value,
      vals = candidates, original_vals = BIC, fit = final$value,
      final_refit_seconds = proc.time()[["elapsed"]] - refit_started,
      decision_rule = decision_rule, threshold = threshold, support_tol = support_tol,
      tuning_protocol = "uploaded_zip_original",
      tie_selection_rule = selection$rule, tie_index_repaired = selection$repaired,
      selected_is_grid_minimum = isTRUE(value == min(candidates$Criterion)))
  }
}

load_original_tuning <- function(package_dir = "Original_Tuning") {
  package_dir <- normalizePath(package_dir, mustWork = TRUE)
  needed <- c("Rcpp", "RcppArmadillo", "plyr")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install these missing packages first: ", paste(missing, collapse = ", "))
  receipt <- read.csv(file.path(package_dir, "SOURCE_MD5.csv"), stringsAsFactors = FALSE)
  hashes <- unname(tools::md5sum(file.path(package_dir, receipt$File)))
  if (anyNA(hashes) || !identical(hashes, receipt$MD5)) stop("Package files changed; use the complete package.")
  original <- new.env(parent = asNamespace("stats"))
  sys.source(file.path(package_dir, "original/BIC_Bpugm.R"), envir = original)
  native <- new.env(parent = asNamespace("stats"))
  sys.source(file.path(package_dir, "repaired/simulation_utils.R"), envir = native)
  message("Compiling the unchanged repaired BPUGM...")
  Rcpp::sourceCpp(file.path(package_dir, "repaired/Bpugm-fun.cpp"), env = native, rebuild = TRUE)
  native$Tune_Bpugm <- zip_build_tuner(native, original)
  native$BIC_Bpugm <- original$BIC_Bpugm
  native$original_source <- original
  native$source_receipt <- receipt
  native$package_dir <- package_dir
  native
}
