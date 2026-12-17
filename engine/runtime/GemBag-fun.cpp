#include <RcppArmadillo.h>
#include <math.h>
#include <cstring>
#include <R.h>
#include <Rinternals.h>
#include "repair_math.h"
#include "fit_checks.h"
#include <vector>
//[[Rcpp::depends(RcppArmadillo)]]
using namespace std;
using namespace arma;
using namespace Rcpp;

// Soft thresholding functions
// Sign function
int sgn(double v) {
  return (v < 0) ? -1 : 1;
}
// Soft thresholding function
double SoftThreshold(double a,double b,double lambda, double c = 0){
  return -c+sgn(c-b/a)*fmax(abs(c-b/a)-lambda/a,0.0);
}
// Cor Soft thresholding
Mat<double> Cor_desc(
  Mat<double> Theta_11_inv,
  double W_22,
  Mat<double> Theta_12,
  Mat<double> S_12,
  double v_0,
  double v_1,
  Mat<double> P_12,
  int n,
  double coordinate_tol = 1e-6
){
  int p = Theta_11_inv.n_rows;
  for( int iter = 0; iter < 1000; iter++){
    Mat<double> Theta_12_1 = Theta_12;
    for(int i = 0; i<p ; i++){
      double b = n*(as_scalar(Theta_11_inv.row(i)*Theta_12)*W_22- \
                        (Theta_11_inv(i,i)*Theta_12(i))*W_22+S_12(i));
      double a = n*Theta_11_inv(i,i)*W_22;
      double lambda = P_12(i)/v_1 + (1-P_12(i))/v_0;
      if (!std::isfinite(a) || a <= 0.0 || !std::isfinite(b) ||
          !std::isfinite(lambda) || lambda <= 0.0)
        Rcpp::stop("Invalid coordinate-descent curvature or penalty");
      Theta_12(i) = SoftThreshold(a,b,lambda);
    }
    
    if (!Theta_12.is_finite()) Rcpp::stop("Coordinate descent produced nonfinite coefficients");
    if ((abs(Theta_12_1 - Theta_12)).max() < coordinate_tol) return Theta_12;
  }
  Rcpp::stop("Coordinate descent did not converge in 1000 iterations");
  return Theta_12; // unreachable
}

// Function for centering matrix
Mat<double> centerMatrix(Mat<double> Y) {
  double m = Y.n_cols;
  mat Y_C = arma::mat(Y);
  for (int j = 0; j < m; ++j) {
    Y_C.col(j) = Y.col(j) - mean(Y.col(j));
  }
  return Y_C;
}
// Function for getting Covariance of a matrix
Mat<double> cov_Y(Mat<double> Y) {
  double n = Y.n_rows;
  int df = n - 1;
  // Centering the matrix!
  mat Y_C = centerMatrix(Y);
  
  // Computing the covariance matrix
  mat cov = Y_C.t()*Y_C/df;
  return cov;
}

// Same GemBag inclusion formula as the submission, evaluated in log space.
// [[Rcpp::export]]
List GemBag_probabilities(List Omega_l, double p_1, double p_2, double v_0, double v_1) {
  using namespace bpugm_repair;
  require_probability(p_1, "p_1"); require_probability(p_2, "p_2");
  require_positive(v_0, "v_0"); require_positive(v_1, "v_1");
  if (v_0 >= v_1) stop("The spike scale must be smaller than the slab scale");
  const int k = Omega_l.size();
  if (k < 1) stop("At least one precision matrix is required");
  const int p = as<arma::mat>(Omega_l[0]).n_rows;
  std::vector<mat> omega(k), probabilities(k, zeros<mat>(p,p));
  for (int g = 0; g < k; ++g) {
    omega[g] = checked_symmetric(as<arma::mat>(Omega_l[g]), "precision for E-step");
    if (omega[g].n_rows != static_cast<arma::uword>(p)) stop("Precision dimensions differ");
  }
  const double logit1 = std::log(p_1) - std::log1p(-p_1);
  const double logit2 = std::log(p_2) - std::log1p(-p_2);
  for (int j = 0; j < p; ++j) {
    for (int h = 0; h < p; ++h) {
      double log_product = 0.0;
      for (int g = 0; g < k; ++g)
        log_product += log_add_exp(std::log(p_2) + slab_log_ratio(omega[g](j,h), v_0, v_1),
                                   std::log1p(-p_2));
      const double shared = logistic(logit1 + log_product);
      for (int g = 0; g < k; ++g)
        probabilities[g](j,h) = shared * logistic(logit2 + slab_log_ratio(omega[g](j,h), v_0, v_1));
    }
  }
  List answer(k);
  for (int g = 0; g < k; ++g) answer[g] = probabilities[g];
  check_probability_list(answer, "GemBag inclusion weights");
  return answer;
}

// S_l must contain centered ML covariance matrices, crossprod(center(Y))/n.
// [[Rcpp::export]]
List GemBag(List S_l, NumericVector n_l, double v_0, double v_1, int maxiter,
            double p_1, double p_2, double tau, double tol = 1e-5,
            int mstep_max_sweeps = 100, double inner_tol = 1e-6) {
  using namespace bpugm_repair;
  require_positive(v_0, "v_0"); require_positive(v_1, "v_1");
  require_positive(tau, "tau"); require_positive(tol, "tol"); require_positive(inner_tol, "inner_tol");
  require_probability(p_1, "p_1"); require_probability(p_2, "p_2");
  if (v_0 >= v_1) stop("The spike scale must be smaller than the slab scale");
  const int k = S_l.size();
  if (k < 1 || n_l.size() != k) stop("S_l and n_l must have the same positive length");
  if (maxiter < 1 || mstep_max_sweeps < 1) stop("Iteration limits must be positive");
  const int p = as<arma::mat>(S_l[0]).n_rows;
  List W_l(k), Theta_l(k), checked_s(k);
  for (int g = 0; g < k; ++g) {
    require_positive(n_l[g], "n_l");
    if (n_l[g] != std::floor(n_l[g])) stop("Sample sizes must be integers");
    const mat s = checked_symmetric(as<arma::mat>(S_l[g]), "S_l");
    if (s.n_rows != static_cast<arma::uword>(p)) stop("S_l dimensions differ");
    vec eigenvalues;
    if (!arma::eig_sym(eigenvalues, s) || eigenvalues.min() < -1e-10 * (1.0 + arma::abs(s).max()))
      stop("S_l must contain positive semidefinite second-moment matrices");
    if (s.diag().min() < 0.0) stop("S_l contains a negative variance");
    checked_s[g] = s; W_l[g] = eye<mat>(p,p); Theta_l[g] = eye<mat>(p,p);
  }
  List P_l = GemBag_probabilities(Theta_l, p_1, p_2, v_0, v_1);
  NumericMatrix trace(maxiter, 5);
  colnames(trace) = CharacterVector::create("iteration", "precision_change", "indicator_change",
                                           "r_input_checksum", "r_output_checksum");
  bool stable = false;
  int iterations = 0;
  double change = R_PosInf;
  for (int iter = 0; iter < maxiter; ++iter) {
    checkUserInterrupt();
    const List theta_old = clone(Theta_l), p_old = clone(P_l);
    P_l = GemBag_probabilities(Theta_l, p_1, p_2, v_0, v_1);
    for (int g = 0; g < k; ++g) {
      mat theta = as<arma::mat>(Theta_l[g]), w = as<arma::mat>(W_l[g]);
      const mat pip = as<arma::mat>(P_l[g]), s = as<arma::mat>(checked_s[g]);
      const int n = static_cast<int>(n_l[g]);
      bool mstep_stable = false;
      for (int sweep = 0; sweep < mstep_max_sweeps; ++sweep) {
        const mat sweep_old = theta;
        for (int j = 0; j < p; ++j) {
          uvec idx = arma::regspace<uvec>(0,p-1); idx.shed_row(j);
          uvec one(1); one(0) = j;
          const mat w11 = w.submat(idx,idx), w12 = w.submat(idx,one);
          const mat theta11_inv = w11 - w12 * w12.t() / w(j,j);
          const double s22 = diagonal_second_moment(s(j,j), n, tau);
          const mat theta12 = Cor_desc(theta11_inv, s22, theta.submat(idx,one), s.submat(idx,one),
                                       v_0, v_1, pip.submat(idx,one), n, inner_tol);
          theta(one,idx) = theta12.t(); theta(idx,one) = theta12;
          theta(j,j) = 1.0/s22 + as_scalar(theta12.t() * theta11_inv * theta12);
          const mat tmp = theta11_inv * theta12;
          w(idx,idx) = theta11_inv + tmp * tmp.t() * s22;
          w(one,idx) = -tmp.t() * s22; w(idx,one) = -tmp * s22; w(j,j) = s22;
        }
        if (relative_change(theta, sweep_old) <= inner_tol) { mstep_stable = true; break; }
      }
      if (!mstep_stable) stop("GemBag precision M-step reached its sweep limit");
      Theta_l[g] = theta; W_l[g] = w;
    }
    const double dc = list_change(Theta_l, theta_old), pc = list_change(P_l, p_old);
    change = std::max(dc, pc);
    trace(iter,0) = iter + 1; trace(iter,1) = dc; trace(iter,2) = pc;
    trace(iter,3) = edge_checksum(p_old); trace(iter,4) = edge_checksum(P_l);
    iterations = iter + 1;
    if (change <= tol) { stable = true; break; }
  }
  const List P_out = GemBag_probabilities(Theta_l, p_1, p_2, v_0, v_1);
  change = std::max(change, list_change(P_out, P_l));
  stable = stable && change <= tol;
  return List::create(_["Omega"] = Theta_l, _["R"] = P_out, _["Sigma"] = W_l,
                      _["diagnostics"] = fit_diagnostics(Theta_l, W_l, stable, iterations, change, tol, trace));
}
