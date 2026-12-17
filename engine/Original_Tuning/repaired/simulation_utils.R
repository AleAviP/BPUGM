# Shared numerical, tuning and evaluation rules. Uses base R only.
check_matrix <- function(x, label = "matrix", square = FALSE) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
      any(dim(x) == 0L) || (square && nrow(x) != ncol(x)))
    stop(label, " must be a finite numeric ", if (square) "square " else "", "matrix")
  x
}

check_symmetric <- function(x, label = "matrix", tol = 1e-10) {
  check_matrix(x, label, square = TRUE)
  if (max(abs(x - t(x))) > tol * (1 + max(abs(x)))) stop(label, " must be symmetric")
  (x + t(x)) / 2
}

checked_chol <- function(x, label = "matrix") {
  x <- check_symmetric(x, label)
  tryCatch(chol(x), error = function(e) stop(label, " must be positive definite"))
}

checked_spd_inverse <- function(x, label = "matrix") chol2inv(checked_chol(x, label))

ml_covariance <- function(y) {
  y <- check_matrix(y, "observations")
  yc <- sweep(y, 2L, colMeans(y), "-")
  crossprod(yc) / nrow(y)
}

residual_moment <- function(y, x, beta) {
  y <- check_matrix(y, "observations")
  x <- check_matrix(x, "design matrix")
  beta <- check_matrix(beta, "mean coefficients")
  if (nrow(x) != nrow(y) || ncol(x) != ncol(beta) || ncol(y) != nrow(beta))
    stop("Incompatible response, design and mean dimensions")
  residual <- y - x %*% t(beta)
  crossprod(residual) / nrow(y)
}

edge_values <- function(x) {
  if (!is.matrix(x) || nrow(x) != ncol(x) || anyNA(x) || any(!is.finite(x))) stop("Invalid edge matrix")
  x[lower.tri(x)]
}

precision_support <- function(omega, tol = 1e-8) {
  if (length(tol) != 1L || !is.finite(tol) || tol < 0) stop("Invalid support tolerance")
  omega <- check_symmetric(omega, "precision")
  checked_chol(omega, "precision")
  support <- abs(omega) > tol
  diag(support) <- FALSE
  support
}

partial_correlation_scores <- function(omega) {
  checked_chol(omega, "precision")
  abs(omega / sqrt(outer(diag(omega), diag(omega))))
}

validate_design <- function(design, support_tol = 1e-8) {
  if (!is.list(design) || !is.list(design$Sigma.s) || !is.list(design$m) ||
      length(design$Sigma.s) != length(design$m) || length(design$m) < 2L)
    stop("Design must contain equally sized Sigma.s and m lists")
  k <- length(design$m)
  p <- nrow(design$Sigma.s[[1L]])
  omega <- support <- vector("list", k)
  for (g in seq_len(k)) {
    sigma <- check_symmetric(design$Sigma.s[[g]], paste("covariance", g))
    if (nrow(sigma) != p || length(design$m[[g]]) != p || any(!is.finite(design$m[[g]])))
      stop("Inconsistent design dimensions or nonfinite means")
    omega[[g]] <- checked_spd_inverse(sigma, paste("covariance", g))
    if (!is.null(design$Omega.s)) {
      given <- check_symmetric(design$Omega.s[[g]], paste("saved precision", g))
      if (!identical(dim(given), dim(sigma)) ||
          max(abs(given %*% sigma - diag(p))) > 1e-7)
        stop("Saved precision and covariance disagree in profile ", g)
      omega[[g]] <- given
    }
    support[[g]] <- precision_support(omega[[g]], support_tol)
    if (!is.null(design$edge_support)) {
      saved <- design$edge_support[[g]]
      if (!is.matrix(saved) || !identical(dim(saved), c(p, p)) || anyNA(saved) ||
          !all(saved %in% c(0, 1)) || any(saved != t(saved)) || any(diag(saved)))
        stop("Invalid saved edge support in profile ", g)
      if (any(saved != support[[g]])) stop("Saved edge support disagrees with final precision")
      support[[g]] <- saved != 0
    }
  }
  effects <- lapply(seq_len(k), function(g) as.vector(omega[[g]] %*% design$m[[g]]))
  if (!is.null(design$canonical.effects)) {
    for (g in seq_len(k)) {
      target <- as.vector(design$canonical.effects[[g]])
      if (length(target) != p || any(!is.finite(target)) || max(abs(effects[[g]] - target)) > 1e-7)
        stop("Saved canonical effects disagree with final covariance and mean in profile ", g)
    }
  }
  design$Omega.s <- omega
  design$edge_support <- support
  design$canonical.effects <- effects
  design$truth_tolerance <- support_tol
  design$realized_edge_counts <- vapply(support, function(z) sum(z[lower.tri(z)]), integer(1))
  design$realized_density <- design$realized_edge_counts / choose(p, 2)
  design$distinct_graphs <- length(unique(vapply(support, function(z) paste(as.integer(edge_values(z)), collapse = ""), character(1))))
  design
}

# Fixed score direction: a larger score always means stronger evidence for an edge.
roc_auc <- function(truth, scores) {
  truth <- as.logical(truth)
  if (length(truth) != length(scores) || anyNA(truth) || any(!is.finite(scores)))
    stop("Invalid AUC inputs")
  pos <- sum(truth); neg <- sum(!truth)
  if (pos == 0L || neg == 0L) return(NA_real_)
  (sum(rank(scores, ties.method = "average")[truth]) - pos * (pos + 1) / 2) / (pos * neg)
}

# Average precision at distinct score groups; tied scores enter together.
average_precision <- function(truth, scores) {
  truth <- as.logical(truth)
  if (length(truth) != length(scores) || anyNA(truth) || any(!is.finite(scores)))
    stop("Invalid average-precision inputs")
  if (!any(truth)) return(NA_real_)
  ordering <- order(scores, decreasing = TRUE)
  target <- truth[ordering]; score <- scores[ordering]
  ends <- c(which(diff(score) != 0), length(score))
  tp <- cumsum(target)[ends]
  sum(diff(c(0, tp)) / sum(truth) * tp / ends)
}

edge_metrics <- function(truth, selected, scores = NULL) {
  if (!is.logical(truth) || !is.logical(selected) || length(truth) == 0L ||
      length(truth) != length(selected) || anyNA(truth) || anyNA(selected))
    stop("Truth and selected edges must be matching nonempty logical vectors")
  tp <- sum(truth & selected); tn <- sum(!truth & !selected)
  fp <- sum(!truth & selected); fn <- sum(truth & !selected)
  sensitivity <- if (tp + fn) tp / (tp + fn) else NA_real_
  specificity <- if (tn + fp) tn / (tn + fp) else NA_real_
  c(Accuracy = (tp + tn) / length(truth), Sensitivity = sensitivity,
    Specificity = specificity, BalancedAccuracy = (sensitivity + specificity) / 2,
    ROC_AUC = if (is.null(scores)) NA_real_ else roc_auc(truth, scores),
    AveragePrecision = if (is.null(scores)) NA_real_ else average_precision(truth, scores),
    TP = tp, TN = tn, FP = fp, FN = fn)
}

decision_precision <- function(omega, pip = NULL, rule = c("precision", "pip_threshold"), threshold = 0.5) {
  rule <- match.arg(rule)
  omega <- check_symmetric(omega, "precision")
  if (rule == "pip_threshold") {
    if (!is.matrix(pip) || !identical(dim(pip), dim(omega)) || any(!is.finite(pip)) ||
        any(pip < 0 | pip > 1) || max(abs(pip - t(pip))) > 1e-10 ||
        length(threshold) != 1L || !is.finite(threshold) || threshold < 0 || threshold > 1)
      stop("Invalid inclusion probabilities or decision threshold")
    mask <- pip > threshold
    diag(mask) <- TRUE
    omega <- omega * mask
  }
  omega
}

# Nominal graph parameter count for the actual matrix scored: p diagonals + edges.
# This is a tuning criterion, not a claim about effective degrees of freedom.
gaussian_criterion <- function(omega, s_ml, n, penalty = c("BIC", "AIC"), mean_df = 0L, support_tol = 1e-8) {
  penalty <- match.arg(penalty)
  omega <- check_symmetric(omega, "scored precision")
  s_ml <- check_symmetric(s_ml, "second moment")
  if (!identical(dim(omega), dim(s_ml)) || length(n) != 1L || !is.finite(n) || n <= 0 ||
      length(mean_df) != 1L || !is.finite(mean_df) || mean_df < 0 ||
      length(support_tol) != 1L || !is.finite(support_tol) || support_tol < 0)
    stop("Invalid criterion inputs")
  upper <- checked_chol(omega, "scored precision")
  df <- nrow(omega) + sum(abs(edge_values(omega)) > support_tol) + mean_df
  loss <- n * (sum(s_ml * t(omega)) - 2 * sum(log(diag(upper))))
  loss + if (penalty == "BIC") log(n) * df else 2 * df
}

first_finite_min <- function(values) {
  eligible <- which(is.finite(values))
  if (!length(eligible)) stop("No valid tuning candidate; inspect the saved candidate diagnostics")
  eligible[which.min(values[eligible])]
}

assert_stable_fit <- function(fit) {
  if (!is.list(fit$diagnostics) || !isTRUE(fit$diagnostics$converged))
    stop("Fit has not met the declared parameter-stability tolerance")
  invisible(fit)
}

capture_candidate <- function(fun) {
  warnings <- character()
  answer <- tryCatch(withCallingHandlers(fun(), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) e)
  if (inherits(answer, "error")) return(list(value = NULL, error = conditionMessage(answer), warnings = warnings,
                                             condition = answer, candidates = answer$candidates))
  list(value = answer, error = "", warnings = warnings)
}

summarize_metrics <- function(rows, requested_replicates) {
  if (!nrow(rows)) return(data.frame())
  metrics <- c("Accuracy", "Sensitivity", "Specificity", "BalancedAccuracy", "ROC_AUC", "AveragePrecision")
  groups <- split(seq_len(nrow(rows)), interaction(rows$Method, rows$Threshold, rows$Profile, drop = TRUE))
  do.call(rbind, lapply(groups, function(idx) {
    block <- rows[idx, , drop = FALSE]
    do.call(rbind, lapply(metrics, function(metric) {
      x <- block[[metric]][is.finite(block[[metric]])]
      count <- length(x)
      data.frame(Method = block$Method[1L], Threshold = block$Threshold[1L], Profile = block$Profile[1L],
                 Metric = metric, Mean = if (count) mean(x) else NA_real_,
                 SD = if (count > 1L) sd(x) else NA_real_,
                 MCSE = if (count > 1L) sd(x) / sqrt(count) else NA_real_,
                 Valid = count, Requested = requested_replicates)
    }))
  }))
}
