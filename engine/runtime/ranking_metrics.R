# Ranking-only numerical tie policy. Does not change fits or edge decisions.
# Scores in this benchmark are probabilities or absolute partial correlations.
# Use sorted anchor groups: each group's span is at most 64 machine epsilons
# times max(1, max(abs(scores))). Avoid chaining a series of near-equalities.
ranking_score_groups <- function(scores) {
  if (!is.numeric(scores) || !length(scores) || any(!is.finite(scores)))
    stop("Ranking scores must be a nonempty finite numeric vector")
  tolerance <- 64 * .Machine$double.eps * max(1, max(abs(scores)))
  ordering <- order(scores)
  groups <- integer(length(scores))
  anchor <- scores[ordering[1L]]
  current <- 1L
  for (index in ordering) {
    if (scores[index] - anchor > tolerance) {
      current <- current + 1L
      anchor <- scores[index]
    }
    groups[index] <- current
  }
  groups
}

roc_auc <- function(truth, scores) {
  truth <- as.logical(truth)
  if (length(truth) != length(scores) || anyNA(truth) || any(!is.finite(scores)))
    stop("Invalid AUC inputs")
  pos <- sum(truth); neg <- sum(!truth)
  if (pos == 0L || neg == 0L) return(NA_real_)
  grouped <- ranking_score_groups(scores)
  (sum(rank(grouped, ties.method = "average")[truth]) - pos * (pos + 1) / 2) / (pos * neg)
}

average_precision <- function(truth, scores) {
  truth <- as.logical(truth)
  if (length(truth) != length(scores) || anyNA(truth) || any(!is.finite(scores)))
    stop("Invalid average-precision inputs")
  if (!any(truth)) return(NA_real_)
  grouped <- ranking_score_groups(scores)
  ordering <- order(grouped, decreasing = TRUE)
  target <- truth[ordering]; score <- grouped[ordering]
  ends <- c(which(diff(score) != 0), length(score))
  tp <- cumsum(target)[ends]
  sum(diff(c(0, tp)) / sum(truth) * tp / ends)
}
