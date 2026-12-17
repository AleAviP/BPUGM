# Graphical lasso fitted and tuned separately within each response profile.
# Source simulation_utils.R first. Each profile has its own AIC search.
fit_single_glasso <- function(s, rho, support_tol = 1e-8, solver_tol = 1e-7,
                              kkt_tol = 1e-4, maxiter = 10000L) {
  s <- check_symmetric(s, "profile ML covariance")
  if (any(diag(s) <= 0)) stop("Graphical lasso requires positive marginal variances")
  if (rho == 0) {
    omega <- checked_spd_inverse(s, "unpenalized profile covariance")
    iterations <- 0L
  } else {
    fit <- glasso::glasso(s = s, rho = rho, penalize.diagonal = FALSE,
                          thr = solver_tol, maxit = maxiter, start = "cold")
    if (length(fit$errflag) && any(!is.finite(fit$errflag) | fit$errflag != 0))
      stop("glasso solver error flag ", paste(fit$errflag, collapse = ", "))
    omega <- check_symmetric(fit$wi, "graphical lasso precision", tol = 10 * solver_tol)
    iterations <- if (length(fit$niter) == 1L) as.integer(fit$niter) else NA_integer_
  }
  # Check the first-order conditions on the precision actually used for scoring.
  covariance <- checked_spd_inverse(omega, "graphical lasso precision")
  residual <- s - covariance
  lower <- lower.tri(omega)
  selected <- abs(omega) > support_tol
  active <- lower & selected
  inactive <- lower & !selected
  error <- max(c(abs(diag(residual)),
                 abs(residual[active] + rho * sign(omega[active])),
                 pmax(abs(residual[inactive]) - rho, 0)))
  limit <- kkt_tol * max(1, max(abs(s)))
  if (!is.finite(error) || error > limit)
    stop(sprintf("Graphical lasso KKT residual %.5g exceeds %.5g", error, limit))
  list(omega = omega, iterations = iterations, kkt_error = error, kkt_limit = limit)
}

Tune_independent_glasso <- function(Y_l, grid, support_tol = 1e-8,
                                    solver_tol = 1e-7, kkt_tol = 1e-4, maxiter = 10000L) {
  if (!requireNamespace("glasso", quietly = TRUE)) stop("Install the glasso package")
  if (!is.list(Y_l) || !length(Y_l) || !is.numeric(grid) || !length(grid) ||
      any(!is.finite(grid)) || any(grid < 0) || anyDuplicated(grid))
    stop("Provide profile data and a unique finite nonnegative graphical lasso grid")
  if (length(support_tol) != 1L || !is.finite(support_tol) || support_tol < 0 ||
      length(solver_tol) != 1L || !is.finite(solver_tol) || solver_tol <= 0 ||
      length(kkt_tol) != 1L || !is.finite(kkt_tol) || kkt_tol <= 0 ||
      length(maxiter) != 1L || !is.finite(maxiter) || maxiter < 1 || maxiter != floor(maxiter))
    stop("Invalid graphical lasso numerical controls")

  tuned <- lapply(seq_along(Y_l), function(g) {
    y <- check_matrix(Y_l[[g]], paste("observations for profile", g))
    if (nrow(y) < 2L || ncol(y) < 2L) stop("Each profile needs at least two observations and variables")
    s <- ml_covariance(y)
    rank_deficient <- qr(sweep(y, 2L, colMeans(y), "-"))$rank < ncol(y)
    tab <- data.frame(Profile = g, rho = grid, Criterion = Inf, Status = "not_run",
                      Message = "", Seconds = NA_real_, Iterations = NA_integer_,
                      KKTError = NA_real_, KKTLimit = NA_real_, Selected = FALSE)
    best <- NULL
    best_score <- Inf
    for (j in seq_along(grid)) {
      rho <- grid[j]
      if (rho == 0 && rank_deficient) {
        tab$Status[j] <- "excluded"
        tab$Message[j] <- "Unpenalized profile precision MLE does not exist for rank-deficient centered data"
        next
      }
      started <- proc.time()[["elapsed"]]
      result <- capture_candidate(function() {
        fit <- fit_single_glasso(s, rho, support_tol, solver_tol, kkt_tol, maxiter)
        score <- gaussian_criterion(fit$omega, s, nrow(y), "AIC", mean_df = ncol(y),
                                    support_tol = support_tol)
        if (!is.finite(score)) stop("Nonfinite graphical lasso AIC")
        list(fit = fit, criterion = score)
      })
      tab$Seconds[j] <- proc.time()[["elapsed"]] - started
      notes <- c(result$error, result$warnings)
      notes <- notes[nzchar(notes)]
      if (length(notes)) {
        tab$Status[j] <- "rejected"
        tab$Message[j] <- paste(notes, collapse = " | ")
        next
      }
      item <- result$value
      tab$Criterion[j] <- item$criterion
      tab$Status[j] <- "accepted"
      tab$Iterations[j] <- item$fit$iterations
      tab$KKTError[j] <- item$fit$kkt_error
      tab$KKTLimit[j] <- item$fit$kkt_limit
      if (item$criterion < best_score) {
        best <- item$fit
        best_score <- item$criterion
      }
    }
    if (!is.null(best)) tab$Selected[first_finite_min(tab$Criterion)] <- TRUE
    list(best = best, tab = tab)
  })

  candidates <- do.call(rbind, lapply(tuned, `[[`, "tab"))
  failed <- which(vapply(tuned, function(x) is.null(x$best), logical(1)))
  if (length(failed)) {
    stop(structure(list(message = paste("No valid independent graphical lasso candidate in profiles",
                                        paste(failed, collapse = ", ")),
                        call = NULL, candidates = candidates),
                   class = c("tuning_failure", "error", "condition")))
  }
  selected <- candidates[candidates$Selected, , drop = FALSE]
  best <- lapply(tuned, `[[`, "best")
  list(rho = selected$rho, val = sum(selected$Criterion), vals = candidates,
       selected_seconds = sum(selected$Seconds),
       fit = list(theta = lapply(best, `[[`, "omega"),
                  diagnostics = list(converged = TRUE,
                                     convergence_definition = "SPD precision and scaled KKT residual",
                                     kkt_error = selected$KKTError, kkt_limit = selected$KKTLimit,
                                     iterations = selected$Iterations)))
}
