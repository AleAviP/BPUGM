# Uploaded tuning definitions with the existing repaired numerical checks.
zip_matrix_search <- function(x, y, xname, yname, evaluate, native) {
  values <- matrix(Inf, length(x), length(y)); rows <- list()
  for (i in seq_along(x)) for (j in seq_along(y)) {
    started <- proc.time()[["elapsed"]]
    result <- native$capture_candidate(function() evaluate(x[i], y[j]))
    ok <- !nzchar(result$error) && !length(result$warnings)
    if (ok && (length(result$value$criterion) != 1L || !is.finite(result$value$criterion))) {
      ok <- FALSE; result$error <- "Nonfinite original ZIP criterion"
    }
    if (ok) values[i,j] <- result$value$criterion
    row <- data.frame(x = x[i], y = y[j], RowIndex = i, ColumnIndex = j,
      Criterion = values[i,j], Status = if (ok) "accepted" else "rejected",
      Message = paste(c(result$error, result$warnings)[nzchar(c(result$error, result$warnings))], collapse = "; "),
      Seconds = proc.time()[["elapsed"]] - started, stringsAsFactors = FALSE)
    names(row)[1:2] <- c(xname, yname); rows[[length(rows)+1L]] <- row
  }
  tab <- do.call(rbind, rows)
  fail <- function(message) stop(structure(list(message = message, call = NULL, candidates = tab),
                                          class = c("tuning_failure", "error", "condition")))
  if (!any(is.finite(values))) fail("No valid original-ZIP tuning candidate")
  # Keep valid archived selections; repair a flat index that is not a minimum.
  selection <- zip_minimum_pair(values)
  idx <- selection$index
  selected <- which(tab$RowIndex == idx[1] & tab$ColumnIndex == idx[2])
  if (length(selected) != 1L || tab$Status[selected] != "accepted")
    fail("Original ZIP tie-selection expression chose an invalid candidate")
  tab$Selected <- seq_len(nrow(tab)) == selected
  is_min <- isTRUE(tab$Criterion[selected] == min(tab$Criterion))
  if (!is_min) fail("Original ZIP tie-selection expression chose a non-minimum; inspect the saved grid")
  started <- proc.time()[["elapsed"]]
  final <- native$capture_candidate(function() evaluate(x[idx[1]], y[idx[2]]))
  if (nzchar(final$error) || length(final$warnings))
    fail(paste("Selected original-ZIP final refit failed:", paste(c(final$error, final$warnings), collapse = "; ")))
  answer <- list(val = tab$Criterion[selected], vals = tab, original_vals = values,
    fit = final$value$fit, selected_seconds = tab$Seconds[selected],
    final_refit_seconds = proc.time()[["elapsed"]] - started,
    selected_is_grid_minimum = is_min, tuning_protocol = "uploaded_zip_original",
    tie_selection_rule = selection$rule, tie_index_repaired = selection$repaired)
  answer[[xname]] <- x[idx[1]]; answer[[yname]] <- y[idx[2]]
  answer
}

install_zip_comparators <- function(native, original) {
  native$Tune_GemBag <- function(v0_l, v1_l, S_l, n_l, maxiter = 500L, p_1 = .5, p_2 = .5) {
    zip_matrix_search(v0_l, v1_l, "v0", "v1", function(v0, v1) {
      fit <- native$GemBag(S_l = S_l, n_l = n_l, v_0 = v0, v_1 = v1,
                           maxiter = maxiter, p_1 = p_1, p_2 = p_2, tau = v0)
      native$assert_stable_fit(fit)
      value <- original$BIC_GemBag(fit$Omega, S_l, fit$R, n_l)
      list(fit = fit, criterion = value)
    }, native)
  }
  native$zip_jgl_score <- function(fit, Y) {
    # Literal uploaded AIC expressions: uncentered crossproduct, exact support count.
    sum(vapply(seq_along(Y), function(g) {
      S <- t(Y[[g]]) %*% t(t(Y[[g]]))
      omega <- fit$theta[[g]]
      native$checked_chol(omega, "JGL precision for original score")
      psych::tr(S %*% omega) - nrow(Y[[g]]) * log(det(omega)) +
        2 * sum(original$edges(omega) != 0)
    }, numeric(1)))
  }
  native$Tune_zip_jgl <- function(Y, grid, penalty) {
    centered_rank_deficient <- any(vapply(Y, function(z)
      qr(sweep(z, 2, colMeans(z), "-"))$rank < ncol(z), logical(1)))
    zip_matrix_search(grid, grid, "lambda1", "lambda2", function(lambda1, lambda2) {
      if (lambda1 == 0 && lambda2 == 0 && centered_rank_deficient)
        stop("Unpenalized separate precision MLE does not exist for rank-deficient centered data")
      fit <- native$fit_jgl_checked(Y, penalty, lambda1, lambda2,
        maxiter = 1000L, tol = if (penalty == "group") 1e-7 else 1e-5,
        stability_tol = 1e-4, truncate = 1e-5)
      list(fit = fit, criterion = native$zip_jgl_score(fit, Y))
    }, native)
  }
  native$Tune_fgl <- function(Y, grid) native$Tune_zip_jgl(Y, grid, "fused")
  native$Tune_ggl <- function(Y, grid) native$Tune_zip_jgl(Y, grid, "group")
  invisible(native)
}

test_zip_comparators <- function(native, original, package_dir) {
  near <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-9, check.attributes = FALSE)))
  mock <- new.env(parent = asNamespace("stats"))
  for (name in c("capture_candidate", "assert_stable_fit", "checked_chol")) mock[[name]] <- native[[name]]
  mock$GemBag <- function(S_l, n_l, v_0, v_1, ...) {
    list(Omega = rep(list(diag(1+v_0+2*v_1, 2)), length(n_l)),
      R = rep(list(matrix(.8, 2, 2)), length(n_l)), Sigma = rep(list(diag(2)), length(n_l)),
      diagnostics = list(converged = TRUE))
  }
  mock$fit_jgl_checked <- function(Y_l, penalty, lambda1, lambda2, ...) {
    list(theta = rep(list(diag(1+lambda1+2*lambda2, 2)), length(Y_l)),
         diagnostics = list(converged = TRUE))
  }
  install_zip_comparators(mock, original)
  oracle <- new.env(parent = asNamespace("stats"))
  for (f in c("BIC_GemBag.R", "fgl_ggl_tune.R"))
    sys.source(file.path(package_dir, "original", f), envir = oracle)
  oracle$k <- 2L; oracle$edges <- original$edges
  oracle$GemBag <- function(...) {
    fit <- mock$GemBag(...); list(Theta = fit$Omega, P = fit$R, W = fit$Sigma)
  }
  oracle$JGL <- function(Y, penalty, lambda1, lambda2, ...) mock$fit_jgl_checked(Y, penalty, lambda1, lambda2)
  a <- list(v0_l = c(.1,.2), v1_l = c(.8,1), S_l = rep(list(diag(2)),2),
            n_l = c(4,4), maxiter = 500L, p_1 = .5, p_2 = .5)
  old <- do.call(oracle$Tune_GemBag, a); new <- do.call(mock$Tune_GemBag, a)
  near(old$vals, new$original_vals); near(old[c("v0","v1","val")], new[c("v0","v1","val")])
  y <- matrix(c(-2,-1,1,2,1,-1,-1,1),4,2) + 2
  Y <- list(y,y); grid <- c(.1,.2)
  for (name in c("Tune_fgl","Tune_ggl")) {
    invisible(capture.output(old <- oracle[[name]](Y,grid)))
    new <- mock[[name]](Y,grid)
    near(old, new[c("lambda1","lambda2")])
    for (i in seq_along(grid)) for (j in seq_along(grid)) {
      omega <- diag(1+grid[i]+2*grid[j],2)
      expected <- 2 * (psych::tr(crossprod(y) %*% omega) - nrow(y)*log(det(omega)))
      near(new$original_vals[i,j], expected)
    }
  }
  message("PASS: GemBag, FGL and GGL tuning agree with the uploaded ZIP definitions on analytic fixtures")
  invisible(TRUE)
}
