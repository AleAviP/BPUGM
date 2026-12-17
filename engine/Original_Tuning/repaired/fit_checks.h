#ifndef BPUGM_FIT_CHECKS_H
#define BPUGM_FIT_CHECKS_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <numeric>

namespace bpugm_repair {
inline void require_positive(double x, const char* name) {
  if (!std::isfinite(x) || x <= 0.0) Rcpp::stop("%s must be finite and positive", name);
}
inline void require_probability(double x, const char* name) {
  if (!std::isfinite(x) || x <= 0.0 || x >= 1.0)
    Rcpp::stop("%s must lie strictly between zero and one", name);
}
inline arma::mat checked_symmetric(const arma::mat& x, const char* name) {
  if (x.n_rows < 2 || x.n_rows != x.n_cols || !x.is_finite())
    Rcpp::stop("%s must be a finite square matrix with at least two variables", name);
  if (arma::abs(x - x.t()).max() > 1e-10 * (1.0 + arma::abs(x).max()))
    Rcpp::stop("%s must be symmetric; regression coefficients are not precision matrices", name);
  return 0.5 * (x + x.t());
}
inline arma::mat checked_inverse(const arma::mat& x, const char* name) {
  arma::mat inverse;
  const arma::mat sym = checked_symmetric(x, name);
  if (!arma::inv_sympd(inverse, sym) || !inverse.is_finite())
    Rcpp::stop("%s must be positive definite", name);
  return inverse;
}
inline void check_probabilities(const arma::mat& x, const char* name) {
  if (!x.is_finite() || x.min() < 0.0 || x.max() > 1.0)
    Rcpp::stop("%s contains invalid probabilities; inspect the E-step before accepting this fit", name);
}
inline void check_probability_list(const Rcpp::List& x, const char* name) {
  for (int j = 0; j < x.size(); ++j) check_probabilities(Rcpp::as<arma::mat>(x[j]), name);
}
inline double relative_change(const arma::mat& x, const arma::mat& old) {
  return arma::abs(x - old).max() / (1.0 + arma::abs(old).max());
}
inline double list_change(const Rcpp::List& x, const Rcpp::List& old,
                          bool edges_only = false) {
  double change = 0.0;
  for (int g = 0; g < x.size(); ++g) {
    const arma::mat current = Rcpp::as<arma::mat>(x[g]);
    const arma::mat previous = Rcpp::as<arma::mat>(old[g]);
    
    if (edges_only) {
      arma::mat difference = arma::abs(current - previous);
      arma::mat magnitude = arma::abs(previous);
      difference.diag().zeros();
      magnitude.diag().zeros();
      change = std::max(change, difference.max() / (1.0 + magnitude.max()));
    } else {
      change = std::max(change, relative_change(current, previous));
    }
  }
  return change;
}
inline double edge_checksum(const Rcpp::List& x) {
  double answer = 0.0;
  for (int j = 0; j < x.size(); ++j) {
    const arma::mat m = Rcpp::as<arma::mat>(x[j]);
    for (arma::uword c = 0; c < m.n_cols; ++c)
      for (arma::uword r = c + 1; r < m.n_rows; ++r) answer += m(r, c);
  }
  return answer;
}
inline Rcpp::List fit_diagnostics(const Rcpp::List& omega, const Rcpp::List& sigma,
                                 bool stable, int iterations, double change,
                                 double tolerance, Rcpp::NumericMatrix trace) {
  Rcpp::NumericVector min_eigen(omega.size());
  double inverse_error = 0.0;
  for (int j = 0; j < omega.size(); ++j) {
    arma::mat om = checked_symmetric(Rcpp::as<arma::mat>(omega[j]), "final precision");
    arma::vec eig;
    if (!arma::eig_sym(eig, om) || eig.min() <= 0.0)
      Rcpp::stop("Final precision is not positive definite");
    min_eigen[j] = eig.min();
    inverse_error = std::max(inverse_error, arma::abs(om * Rcpp::as<arma::mat>(sigma[j]) -
                             arma::eye<arma::mat>(om.n_rows, om.n_cols)).max());
  }
  if (!std::isfinite(inverse_error) || inverse_error > 1e-6)
    Rcpp::stop("Precision and covariance states are not inverse-consistent");
  Rcpp::NumericMatrix used = trace(Rcpp::Range(0, iterations - 1), Rcpp::_);
  Rcpp::colnames(used) = Rcpp::colnames(trace);
  return Rcpp::List::create(Rcpp::_ ["converged"] = stable,
                            Rcpp::_ ["iterations"] = iterations,
                            Rcpp::_ ["max_parameter_change"] = change,
                            Rcpp::_ ["tolerance"] = tolerance,
                            Rcpp::_ ["min_precision_eigenvalues"] = min_eigen,
                            Rcpp::_ ["inverse_max_error"] = inverse_error,
                            Rcpp::_ ["trace"] = used,
                            Rcpp::_ ["convergence_definition"] = "parameter stability, not a global optimum certificate");
}
}  // namespace bpugm_repair
#endif
