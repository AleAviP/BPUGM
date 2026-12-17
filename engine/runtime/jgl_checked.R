# JGL exposes no native convergence flag. Require SPD output, no warnings, and
# agreement with an independent tighter continuation from the returned precision.
fit_jgl_checked <- function(Y_l, penalty, lambda1, lambda2, maxiter = 1000L,
                             tol = 1e-5, stability_tol = 1e-4, truncate = 1e-5) {
  controls <- list(Y = Y_l, penalty = penalty, lambda1 = lambda1, lambda2 = lambda2,
                   maxiter = maxiter, tol = tol, weights = "equal", truncate = truncate,
                   return.whole.theta = TRUE)
  jgl <- JGL::JGL
  jgl_env <- new.env(parent = environment(jgl))
  jgl_env$graph.adjacency <- igraph::graph_from_adjacency_matrix
  jgl_env$clusters <- igraph::components
  environment(jgl) <- jgl_env
  first <- do.call(jgl, controls)
  lapply(first$theta, checked_chol, label = "JGL precision")
  controls$warm <- first$theta
  controls$tol <- tol / 10
  second <- do.call(jgl, controls)
  lapply(second$theta, checked_chol, label = "continued JGL precision")
  change <- max(vapply(seq_along(Y_l), function(g) {
    max(abs(second$theta[[g]] - first$theta[[g]])) / (1 + max(abs(first$theta[[g]])))
  }, numeric(1)))
  if (!is.finite(change) || change > stability_tol) stop("JGL continuation did not meet the stability tolerance")
  second$diagnostics <- list(converged = TRUE, convergence_definition = "agreement with tighter warm continuation; JGL has no native status",
                             max_parameter_change = change, tolerance = stability_tol,
                             maxiter = maxiter, tol = tol / 10, weights = "equal", truncate = truncate)
  second
}

Tune_jgl <- function(GnoX, grid, penalty = c("fused", "group"), support_tol = 1e-8,
                      fit_control = list(maxiter = 1000L, tol = 1e-5, stability_tol = 1e-4, truncate = 1e-5)) {
  penalty <- match.arg(penalty)
  if (!length(GnoX) || !length(grid) || any(!is.finite(grid)) || any(grid < 0)) stop("Invalid JGL data or grid")
  k <- length(GnoX)
  n_l <- vapply(GnoX, nrow, integer(1))
  second <- lapply(GnoX, ml_covariance)
  singular_mle <- any(vapply(GnoX, function(y) {
    qr(sweep(y, 2L, colMeans(y), "-"))$rank < ncol(y)
  }, logical(1)))
  candidates <- expand.grid(lambda1 = grid, lambda2 = grid)
  candidates$Criterion <- Inf; candidates$Status <- "not_run"; candidates$Message <- ""
  candidates$Seconds <- NA_real_
  best_fit <- NULL; best_value <- Inf
  for (a in seq_len(nrow(candidates))) {
    pars <- candidates[a, ]
    if (pars$lambda1 == 0 && pars$lambda2 == 0 && singular_mle) {
      candidates$Status[a] <- "excluded"
      candidates$Message[a] <- "Unpenalized separate precision MLE does not exist for a rank-deficient centered sample"
      next
    }
    started <- proc.time()[["elapsed"]]
    result <- capture_candidate(function() {
      fit <- do.call(fit_jgl_checked, c(list(Y_l = GnoX, penalty = penalty,
                       lambda1 = pars$lambda1, lambda2 = pars$lambda2), fit_control))
      value <- sum(vapply(seq_len(k), function(g) {
        gaussian_criterion(fit$theta[[g]], second[[g]], n_l[g], "AIC",
                           mean_df = ncol(GnoX[[g]]), support_tol = support_tol)
      }, numeric(1)))
      if (!is.finite(value)) stop("Nonfinite AIC")
      list(fit = fit, criterion = value)
    })
    candidates$Seconds[a] <- proc.time()[["elapsed"]] - started
    if (nzchar(result$error) || length(result$warnings)) {
      candidates$Status[a] <- "rejected"
      candidates$Message[a] <- paste(c(result$error, result$warnings)[nzchar(c(result$error, result$warnings))], collapse = "; ")
      next
    }
    candidates$Criterion[a] <- result$value$criterion; candidates$Status[a] <- "accepted"
    if (candidates$Criterion[a] < best_value) { best_fit <- result$value$fit; best_value <- candidates$Criterion[a] }
  }
  if (all(!is.finite(candidates$Criterion))) {
    condition <- structure(list(message = paste("No valid", penalty, "JGL tuning candidate"), call = NULL,
                                candidates = candidates), class = c("tuning_failure", "error", "condition"))
    stop(condition)
  }
  a <- first_finite_min(candidates$Criterion)
  list(lambda1 = candidates$lambda1[a], lambda2 = candidates$lambda2[a],
       val = candidates$Criterion[a], vals = candidates, fit = best_fit, support_tol = support_tol)
}

Tune_fgl <- function(GnoX, grid, ...) Tune_jgl(GnoX, grid, penalty = "fused", ...)
# GGL needs tighter solver accuracy for the existing continuation acceptance check.
Tune_ggl <- function(GnoX, grid, ...,
                     fit_control = list(maxiter = 1000L, tol = 1e-7,
                                        stability_tol = 1e-4, truncate = 1e-5)) {
  Tune_jgl(GnoX, grid, penalty = "group", fit_control = fit_control, ...)
}
