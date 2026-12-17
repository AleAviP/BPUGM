# The archived scorer and tuner are used as independent runtime references.
test_original_tuning <- function(native) {
  near <- function(x, y, label, tol = 1e-9) {
    if (!isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE)))
      stop("Original-tuning check failed: ", label)
  }
  y <- matrix(c(-2, -1, 1, 2, 1, -1, -1, 1), 4, 2)
  x <- matrix(1, 4, 1); beta <- matrix(c(3, -2), 2, 1)
  near(native$cov_Y(native$Y_hat(y, x, beta)), stats::cov(y), "original centering and n-1 divisor")
  mock <- new.env(parent = asNamespace("stats"))
  for (name in c("cov_Y", "Y_hat", "capture_candidate", "assert_stable_fit")) mock[[name]] <- native[[name]]
  mock$Bpugm <- function(Y_l, X_l, Beta_ini, Omega_ini, n_l, v_0, v_1, l_0, ...) {
    # An analytic family with a unique minimizer over the small reference grid.
    scale <- 1 + v_0 + 2*v_1 + 4*l_0
    list(Omega = rep(list(diag(scale, 2)), 2), R = rep(list(matrix(.2, 2, 2)), 2),
         Beta = rep(list(matrix(0, 2, 1)), 2), Theta = matrix(.2, 2, 1),
         diagnostics = list(converged = TRUE, iterations = 1L))
  }
  archived <- new.env(parent = asNamespace("stats"))
  sys.source(file.path(native$package_dir, "original/BIC_Bpugm.R"), envir = archived)
  for (name in c("Bpugm", "cov_Y", "Y_hat")) archived[[name]] <- mock[[name]]
  restored <- zip_build_tuner(mock, archived)
  args <- list(Y_l = list(y, y), X_l = list(x, x), Beta_ini = rep(list(matrix(0, 2, 1)), 2),
    Omega_ini = rep(list(diag(2)), 2), n_l = rep(4, 2), v0_l = c(.1, .2),
    v1_l = c(.8, 1), l0_l = c(.01, .02), l_1 = 5,
    p_1 = .5, p_2 = .5, p_3 = .5, p_4 = .5, maxiter = 500L)
  invisible(utils::capture.output(old <- do.call(archived$Tune_Bpugm, args)))
  new <- do.call(restored, args)
  near(old$vals, new$original_vals, "every original criterion value")
  near(old[c("v0", "v1", "l0", "val")], new[c("v0", "v1", "l0", "val")], "original selected tuple")
  stopifnot(nrow(new$vals) == 8L, all(new$vals$Status == "accepted"), sum(new$vals$Selected) == 1L)
  # Retain exactly the uploaded tie behavior, rather than silently replacing it.
  base_fake <- mock$Bpugm
  mock$Bpugm <- function(...) base_fake(Y_l = NULL, X_l = NULL, Beta_ini = NULL,
    Omega_ini = NULL, n_l = NULL, v_0 = .1, v_1 = .8, l_0 = .01)
  archived$Bpugm <- mock$Bpugm
  invisible(utils::capture.output(old_tie <- do.call(archived$Tune_Bpugm, args)))
  new_tie <- do.call(restored, args)
  near(old_tie[c("v0", "v1", "l0", "val")], new_tie[c("v0", "v1", "l0", "val")], "uploaded tie rule")
  # One failed numerical candidate is logged without accepting it or ending the grid.
  mock$Bpugm <- function(..., v_0, v_1, l_0) {
    if (v_0 == .1 && v_1 == .8 && l_0 == .01) stop("intentional test rejection")
    base_fake(..., v_0 = v_0, v_1 = v_1, l_0 = l_0)
  }
  rejected <- do.call(restored, args)
  stopifnot(sum(rejected$vals$Status == "rejected") == 1L,
            rejected$vals$Status[rejected$vals$Selected] == "accepted")
  message("PASS: original ZIP covariance, score, selected tuple and ties; numerical rejection retained.")
  invisible(TRUE)
}
