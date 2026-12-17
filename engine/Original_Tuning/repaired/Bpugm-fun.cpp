#include <RcppArmadillo.h>
#include <math.h>
#include <cstring>
#include <R.h>
#include <Rinternals.h>
#include "repair_math.h"
#include "fit_checks.h"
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
  Mat<double> Omega_11_inv,
  double Sigma_22,
  Mat<double> Omega_12,
  Mat<double> S_12,
  double v_0,
  double v_1,
  Mat<double> R_12,
  int n,
  double coordinate_tol = 1e-6
){
  int p = Omega_11_inv.n_rows;
  for( int iter = 0; iter < 1000; iter++){
    Mat<double> Omega_12_1 = Omega_12;
    for(int i = 0; i<p ; i++){
      double b = n*(as_scalar(Omega_11_inv.row(i)*Omega_12)*Sigma_22- \
                        (Omega_11_inv(i,i)*Omega_12(i))*Sigma_22+S_12(i));
      double a = n*Omega_11_inv(i,i)*Sigma_22;
      double lambda = R_12(i)/v_1 + (1-R_12(i))/v_0;
      if (!std::isfinite(a) || a <= 0.0 || !std::isfinite(b) ||
          !std::isfinite(lambda) || lambda <= 0.0)
        Rcpp::stop("Invalid coordinate-descent curvature or penalty");
      Omega_12(i) = SoftThreshold(a,b,lambda);
    }
    
    if (!Omega_12.is_finite()) Rcpp::stop("Coordinate descent produced nonfinite coefficients");
    if ((abs(Omega_12_1 - Omega_12)).max() < coordinate_tol) return Omega_12;
  }
  Rcpp::stop("Coordinate descent did not converge in 1000 iterations");
  return Omega_12; // unreachable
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
// [[Rcpp::export]] 
Mat<double> cov_Y(Mat<double> Y) {
  double n = Y.n_rows;
  int df = n - 1;
  // Centering the matrix!
  mat Y_C = centerMatrix(Y);
  
  // Computing the covariance matrix
  mat cov = Y_C.t()*Y_C/df;
  return cov;
}

// Function for getting Yhat
// [[Rcpp::export]] 
Mat<double> Y_hat(Mat<double> Y, Mat<double> X, Mat<double> Beta) {
  // Computing Y hat
  mat Y_hat = Y - X*Beta.t();
  return Y_hat;
}

// Gaussian likelihood statistic for a fitted mean. Do not re-center residuals.
// [[Rcpp::export]]
arma::mat residual_second_moment(const arma::mat& residuals) {
  if (residuals.n_rows == 0 || !residuals.is_finite())
    Rcpp::stop("Residuals must be finite and nonempty");
  return residuals.t() * residuals / static_cast<double>(residuals.n_rows);
}
// Function for obtaining the log-density of a Normal
vec density_norm_log(vec x, double mu, double sigma) {
  vec dens = -0.5*log(sigma*sigma*2*M_PI) * ones<vec>(x.n_elem);
  dens += - (pow(x-mu,2))/(2 * pow(sigma, 2)); 
  return dens;
}
// Function for obtaining the log-density of a Normal
Mat<double> density_laplace(Mat<double> Omega, double v) {
  double p = Omega.n_cols;
  mat dens = ones(p, p);
  dens = (1/(2*v))*exp(-abs(Omega)/v);
  return dens;
}
// Function for obtaining Beta SSL
Mat<double> M_beta(mat YtX, double n, mat Theta, vec d){
  double p = Theta.n_cols;
  mat D = eye<mat>(p, p);
  D.diag() = d;
  mat Beta = bpugm_repair::checked_inverse((Theta*n)+D, "mean-update precision")*Theta*YtX;
  return Beta;
}
// Function for obtaining the D matrix and the E-step for theta
mat E_theta_EMVS(List Beta_l, double l_0, double l_1, double p_2) {
  
  int k = Beta_l.size();
  int p = as<arma::mat>(Beta_l[0]).n_rows;
  mat stars(p, 2);
  
  // Compute theta_star
  vec dens0 = ones<vec>(p)*0;
  vec dens1 = ones<vec>(p);
  for(int i = 0; i < k; i++) {
    dens0 += density_norm_log(Beta_l[i], 0.0, sqrt(l_0));
    dens1 += density_norm_log(Beta_l[i], 0.0, sqrt(l_1));
  }
  
  stars.col(1) = 1/ (1 + ((1 - p_2)/p_2)*exp((dens0 - dens1)));
  
  // Compute d_star
  stars.col(0) =  stars.col(1)/l_1 + (1-stars.col(1))/l_0;  
  return stars;
}
// Function for obtaining the D matrix and the E-step for theta
// [[Rcpp::export]] 
mat E_theta_old(List Beta_l, List Omega_l, double l_0, double l_1, double v_0, double v_1, double p_1, double p_2, double p_3, double p_4) {
  
  int k = Beta_l.size();
  int p = as<arma::mat>(Beta_l[0]).n_rows;
  mat stars(p, 2);
  
  vec dens0 = ones<vec>(p)*0;
  vec dens1 = ones<vec>(p)*0;
  mat dens0_w = ones(p, p);
  mat dens1_w = ones(p, p);
  List F0_omega_x(k);
  List F1_omega_x(k);
  for(int i = 0; i < k; i++) {
    dens0 += density_norm_log(Beta_l[i], 0.0, sqrt(l_0));
    dens1 += density_norm_log(Beta_l[i], 0.0, sqrt(l_1));
    F0_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_0);
    F1_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_1);
    dens0_w = dens0_w % as<arma::mat>(F0_omega_x[i]);
    dens1_w = dens1_w % as<arma::mat>(F1_omega_x[i]);
  }
  
  mat W_0j = as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])*(p_1*(1-p_4)+1-p_1) +
    as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])*p_1*p_4;
  
  mat W_1j = as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])*(p_1*p_2*pow((1-p_3),2) + p_1*(1-p_2)*(1-p_4) + 1-p_1 ) +
    as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])*p_1*p_2*p_3*(1-p_3) +
    as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])*p_1*p_2*p_3*(1-p_3) +
    as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])*(p_1*p_2*pow(p_3,2)+p_1*(1-p_2)*p_4);
  
  vec W_0 = arma::sum(W_0j, 1);
  vec W_1 = arma::sum(W_1j, 1);
  
  // Compute theta_star
  stars.col(1) = (p_2*exp(dens1)%W_1)/ (p_2*exp(dens1)%W_1 + (1 - p_2)*exp(dens0)%W_0);
  
  // Compute d_star
  stars.col(0) =  stars.col(1)/l_1 + (1-stars.col(1))/l_0;
  
  //return stars;
  return stars;
}

// [[Rcpp::export]] 
mat E_theta(List Beta_l, List Omega_l, double l_0, double l_1, double v_0, double v_1, double p_1, double p_2, double p_3, double p_4) {
  
  int k = Beta_l.size();
  int p = as<arma::mat>(Beta_l[0]).n_rows;
  mat stars(p, 2);
  
  vec dens0 = ones<vec>(p)*0;
  vec dens1 = ones<vec>(p)*0;
  mat dens0_w = ones(p, p);
  mat dens1_w = ones(p, p);
  mat aux_w_x = ones(p, p);
  List F0_omega_x(k);
  List F1_omega_x(k);
  for(int i = 0; i < k; i++) {
    dens0 += density_norm_log(Beta_l[i], 0.0, sqrt(l_0));
    dens1 += density_norm_log(Beta_l[i], 0.0, sqrt(l_1));
    F0_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_0);
    F1_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_1);
    dens0_w = dens0_w % as<arma::mat>(F0_omega_x[i]);
    dens1_w = dens1_w % as<arma::mat>(F1_omega_x[i]);
  }
  if (k == 2) {
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1]) +
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1]))*p_1*p_2*p_3*(1-p_3);
  }if (k == 3) {
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2]))*p_1*p_2*p_3*pow((1-p_3),2)+
      (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2]))*p_1*p_2*pow(p_3,2)*(1-p_3);
  }if (k == 4){
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F0_omega_x[3]) +
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3]))*p_1*p_2*p_3*pow((1-p_3),3)+
      (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F1_omega_x[3]))*p_1*p_2*pow(p_3,2)*pow((1-p_3),2)+
      (as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3]))*p_1*p_2*pow(p_3,3)*(1-p_3);
  }
  
  mat W_0j = dens0_w*(1-p_1*p_4) + dens1_w*p_1*p_4;
  
  mat W_1j = dens0_w*(p_1*p_2*pow((1-p_3),k) + p_1*(1-p_2)*(1-p_4) + (1-p_1) ) +
    dens1_w*(p_1*p_2*pow(p_3,k)+p_1*(1-p_2)*p_4) +
    aux_w_x;
  
  vec W_0 = arma::sum(W_0j, 1);
  vec W_1 = arma::sum(W_1j, 1);
  
  // Compute theta_star
  stars.col(1) = (p_2*exp(dens1)%W_1)/ (p_2*exp(dens1)%W_1 + (1 - p_2)*exp(dens0)%W_0);
  
  // Compute d_star
  stars.col(0) =  stars.col(1)/l_1 + (1-stars.col(1))/l_0;
  
  List returnL;
  returnL["stars"] = stars;
  returnL["W1"] = W_1;
  returnL["W0"] = W_0;
    
  return stars;
  //return returnL;
}

// Function for obtaining the D matrix and the E-step for theta
// [[Rcpp::export]] 
List E_step_r_x(List Omega_l, double p_1, double p_3, double v_0, double v_1){
  int k = Omega_l.size();
  int p = as<arma::mat>(Omega_l[0]).n_rows;
  mat S1 = ones(p, p);
  mat S2 = ones(p, p);
  List F0_omega_x(k);
  List F1_omega_x(k);
  for(int i = 0; i < k; i++) {
    F0_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_0);
    F1_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_1);
    S1 = S1 % (p_3*as<arma::mat>(F1_omega_x[i]) + (1-p_3)*as<arma::mat>(F0_omega_x[i]));
    S2 = S2 % (as<arma::mat>(F0_omega_x[i]));
  }
  mat shrk = (p_1*S1)/(p_1*S1+(1-p_1)*S2);
  
  List R_l(k);
  for(int i = 0; i < k; i++) {
    R_l[i] = shrk % ((p_3*as<arma::mat>(F1_omega_x[i]))/(p_3*as<arma::mat>(F1_omega_x[i]) + (1-p_3)*as<arma::mat>(F0_omega_x[i])));
  }
  
  return R_l;
}
// Conditional probability of the shared slab given gamma=1 and the shared
// branch, under the scalar-density approximation. The full R update below
// still uses its existing approximations for gamma and endpoint indicators.
// [[Rcpp::export]]
arma::mat BPUGM_shared_slab_probability(List Omega_l, double p_4,
                                       double v_0, double v_1) {
  using namespace bpugm_repair;
  require_probability(p_4, "p_4");
  require_positive(v_0, "v_0"); require_positive(v_1, "v_1");
  if (v_0 >= v_1 || Omega_l.size() < 1) stop("Invalid shared-slab inputs");
  const int p = as<arma::mat>(Omega_l[0]).n_rows;
  mat log_odds(p,p);
  log_odds.fill(std::log(p_4) - std::log1p(-p_4));
  for (int g = 0; g < Omega_l.size(); ++g) {
    const mat omega = checked_symmetric(as<arma::mat>(Omega_l[g]), "shared-slab precision");
    if (omega.n_rows != static_cast<arma::uword>(p)) stop("Precision dimensions differ");
    for (arma::uword j = 0; j < omega.n_cols; ++j)
      for (arma::uword i = 0; i < omega.n_rows; ++i)
        log_odds(i,j) += slab_log_ratio(omega(i,j),v_0,v_1);
  }
  for (arma::uword i = 0; i < log_odds.n_elem; ++i) log_odds(i) = logistic(log_odds(i));
  check_probabilities(log_odds,"shared-slab probabilities");
  return log_odds;
}

// Function for obtaining the D matrix and the E-step for theta
// [[Rcpp::export]] 
List E_r_x(List Omega_l,List Beta_l, List Rx_l, Mat<double> Theta, double v_0, double v_1, double l_0, double l_1, double p_1, double p_2, double p_3, double p_4){
  int k = Omega_l.size();
  int p = as<arma::mat>(Omega_l[0]).n_rows;
  
  mat Theta_C = (1-Theta);
    
  mat Theta_i_Theta_j = Theta * Theta.t();
  mat H0_Theta_ij = 1.0 - Theta_i_Theta_j;
  
  List H1_x(k);
  List F0_omega_x(k);
  List F1_omega_x(k);
  List F0_b_x(k);
  List F1_b_x(k);
  List S_ij_x(k);
  List R_ij_x(k);
  mat F1_Bi_Bj = ones(p, p);
  mat F0_Bi_Bj = ones(p, p);
  mat F10_Bi_Bj = ones(p, p);
  mat F01_Bi_Bj = ones(p, p);
  mat F0_omega = ones(p, p);
  mat F1_omega = ones(p, p);
  mat aux_w_x = ones(p, p);
  for(int i = 0; i < k; i++) {
    F0_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_0);
    F1_omega_x[i] = density_laplace(as<arma::mat>(Omega_l[i]),v_1);
    H1_x[i] = p_3*as<arma::mat>(F1_omega_x[i])/(p_3*as<arma::mat>(F1_omega_x[i]) + (1-p_3)*as<arma::mat>(F0_omega_x[i]));
    F0_b_x[i] = exp(density_norm_log(Beta_l[i], 0.0, sqrt(l_0)));
    F1_b_x[i] = exp(density_norm_log(Beta_l[i], 0.0, sqrt(l_1)));
    mat F1_b = as<arma::mat>(F1_b_x[i]);
    mat F0_b = as<arma::mat>(F0_b_x[i]);
    F1_Bi_Bj = F1_Bi_Bj % (F1_b * F1_b.t());
    F0_Bi_Bj = F0_Bi_Bj % (F0_b * F0_b.t());
    F10_Bi_Bj = F10_Bi_Bj % (F1_b * F0_b.t());
    F01_Bi_Bj = F01_Bi_Bj % (F0_b * F1_b.t());
    F0_omega = F0_omega % as<arma::mat>(F0_omega_x[i]);
    F1_omega = F1_omega % as<arma::mat>(F1_omega_x[i]);
  }
  
  if (k == 2) {
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1]) +
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1]))*p_3*(1-p_3);
  }if (k == 3) {
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2]))*p_3*pow((1-p_3),2)+
      (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2]))*pow(p_3,2)*(1-p_3);
  }if (k == 4){
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F0_omega_x[3]) +
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3]))*p_3*pow((1-p_3),3)+
      (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F1_omega_x[3]))*pow(p_3,2)*pow((1-p_3),2)+
      (as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])% as<arma::mat>(F1_omega_x[3])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2])% as<arma::mat>(F0_omega_x[3]))*pow(p_3,3)*(1-p_3);
  }
  
  //mat f1 = pow(p_2,2) * f1_b_all * f1_b_all.t();
  mat fT = (pow(p_2,2) * F1_Bi_Bj) + (p_2*(1-p_2) * (F10_Bi_Bj + F01_Bi_Bj)) + (pow((1-p_2),2) * F0_Bi_Bj) ;
  
  //mat g1_1 = f1 % ((pow(p_3,2) * as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])) + ((1-p_3)*p_3 * as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])) + (p_3 * (1-p_3) * as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])) + (pow(1-p_3,2) * as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])));
  mat g1_1 = F1_omega % ((pow(p_3,k) * pow(p_2,2) * F1_Bi_Bj) + p_4 * ((p_2*(1-p_2) * (F10_Bi_Bj + F01_Bi_Bj)) + (pow((1-p_2),2) * F0_Bi_Bj)));
  mat g1_0 = F0_omega % ((pow((1-p_3),k) * pow(p_2,2) * F1_Bi_Bj) + (1-p_4) * ((p_2*(1-p_2) * (F10_Bi_Bj + F01_Bi_Bj)) + (pow((1-p_2),2) * F0_Bi_Bj)));
  mat g1_2 = (p_2 * p_2) * (F1_Bi_Bj % aux_w_x);
  //mat g1_2 = (fT-f1) % ((p_4 * as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])) + ( (1-p_4) * as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])));
  mat g1 = g1_0 + g1_1 + g1_2;
  mat g0 = F0_omega % fT;
  
  mat gamma = (p_1 * g1) / (p_1 * g1 + (1.0 - p_1) * g0);
  
  // Preserve the existing factorized E-step, but condition the shared indicator
  // jointly on all profiles. Rx_l is retained only for interface compatibility.
  // Configuration-specific SPD normalizers remain omitted as in the existing
  // approximation; these are not exact posterior probabilities for that prior.
  (void)Rx_l;
  const mat shared_slab = BPUGM_shared_slab_probability(Omega_l, p_4, v_0, v_1);
  for(int i = 0; i < k; i++) {
    R_ij_x[i] = gamma % ((Theta_i_Theta_j % as<arma::mat>(H1_x[i])) + (shared_slab % H0_Theta_ij));
    //R_ij_x[i] = gamma % ((Theta_i_Theta_j % as<arma::mat>(H1_x[i])) + (as<arma::mat>(H0_x[i]) % H0_Theta_ij));
  }
  //S_ij_x[0] = (Theta_i_Theta_j % as<arma::mat>(H1_x[0])) + (as<arma::mat>(Rx_l[1]) % as<arma::mat>(H0_x[0]) % H0_Theta_ij);
  //S_ij_x[1] = (Theta_i_Theta_j % as<arma::mat>(H1_x[1])) + (as<arma::mat>(Rx_l[0]) % as<arma::mat>(H0_x[1]) % H0_Theta_ij);
  
  //R_ij_x[0] = gamma % as<arma::mat>(S_ij_x[0]);
  //R_ij_x[1] = gamma % as<arma::mat>(S_ij_x[1]);
  
  //List P_l(6);
  //P_l(0) = F1_Bi_Bj;
  //P_l(1) = F0_Bi_Bj;
  //P_l(2) = S_ij_x;
  //P_l(3) = R_ij_x;
  //P_l(4) = F1_b_x;
  //P_l(5) = F0_b_x;
  
  return R_ij_x;
  //return P_l;
}
// Intercept-only profile model; the first profile retains the original fixed-zero mean.
// [[Rcpp::export]]
List Bpugm(
    List Y_l, List X_l, List Beta_ini, List Omega_ini, NumericVector n_l,
    double v_0, double v_1, double l_0, double l_1, int maxiter,
    double p_1, double p_2, double p_3, double p_4, double tau,
    double tol = 1e-5, int mstep_max_sweeps = 100, double inner_tol = 1e-6
){
  using namespace bpugm_repair;
  require_positive(v_0, "v_0"); require_positive(v_1, "v_1");
  require_positive(l_0, "l_0"); require_positive(l_1, "l_1");
  require_positive(tau, "tau"); require_positive(tol, "tol");
  require_positive(inner_tol, "inner_tol");
  require_probability(p_1, "p_1"); require_probability(p_2, "p_2");
  require_probability(p_3, "p_3"); require_probability(p_4, "p_4");
  if (v_0 >= v_1 || l_0 >= l_1) stop("Spike scales must be smaller than slab scales");
  const int k = Y_l.size();
  if (k < 2 || k > 4) stop("This BPUGM E-step currently supports only 2, 3, or 4 profiles");
  if (X_l.size() != k || Beta_ini.size() != k || Omega_ini.size() != k || n_l.size() != k)
    stop("All profile lists and n_l must have the same length");
  if (maxiter < 1 || mstep_max_sweeps < 1) stop("Iteration limits must be positive");
  const int p = as<arma::mat>(Y_l[0]).n_cols;
  if (p < 2) stop("At least two response variables are required");
  List Sigma_l(k), Omega_l(k), Beta_l(k), YtX_l(k);
  for (int g = 0; g < k; ++g) {
    const mat y = as<arma::mat>(Y_l[g]);
    const mat x = as<arma::mat>(X_l[g]);
    const mat beta = as<arma::mat>(Beta_ini[g]);
    require_positive(n_l[g], "n_l");
    if (n_l[g] != std::floor(n_l[g]) || n_l[g] != y.n_rows || y.n_cols != p || !y.is_finite())
      stop("n_l must equal the number of observations in each finite response matrix");
    if (x.n_rows != y.n_rows || x.n_cols != 1 || !x.is_finite() || arma::abs(x - 1.0).max() > 1e-12)
      stop("Bpugm currently requires one all-ones intercept column in each X_l matrix");
    if (beta.n_rows != p || beta.n_cols != 1 || !beta.is_finite())
      stop("Each Beta_ini must be a finite p-by-1 mean vector");
    if (g == 0 && arma::abs(beta).max() > 1e-12)
      stop("The baseline mean is fixed at zero; its initializer must be zero");
    mat omega = checked_symmetric(as<arma::mat>(Omega_ini[g]), "Omega_ini");
    if (omega.n_rows != static_cast<arma::uword>(p)) stop("Omega_ini has the wrong dimension");
    Sigma_l[g] = checked_inverse(omega, "Omega_ini");
    Omega_l[g] = omega;
    YtX_l[g] = y.t() * x;
    Beta_l[g] = beta;
  }
  List R_l = E_step_r_x(Omega_l, p_1, p_3, v_0, v_1);
  check_probability_list(R_l, "initial inclusion weights");
  NumericMatrix trace(maxiter, 7);
  colnames(trace) = CharacterVector::create("iteration", "precision_change", "mean_change",
      "indicator_change", "theta_change", "r_input_checksum", "r_output_checksum");
  mat previous_theta;
  bool stable = false;
  int iterations = 0;
  double change = R_PosInf;
  for (int iter = 0; iter < maxiter; ++iter) {
    checkUserInterrupt();
    const List omega_old = clone(Omega_l), beta_old = clone(Beta_l), r_old = clone(R_l);
    const mat stars = E_theta(Beta_l, Omega_l, l_0, l_1, v_0, v_1, p_1, p_2, p_3, p_4);
    if (!stars.is_finite()) stop("Nonfinite mean-indicator E-step");
    const vec D = stars.col(0), theta = stars.col(1);
    check_probabilities(theta, "mean-indicator weights");
    // Update the persistent state; declaring another List here shadows it.
    R_l = E_r_x(Omega_l, Beta_l, r_old, theta, v_0, v_1, l_0, l_1, p_1, p_2, p_3, p_4);
    check_probability_list(R_l, "inclusion weights");
    for (int g = 0; g < k; ++g) {
      mat omega = as<arma::mat>(Omega_l[g]), sigma = as<arma::mat>(Sigma_l[g]);
      const mat r = as<arma::mat>(R_l[g]);
      const mat ytx = as<arma::mat>(YtX_l[g]);
      const mat s = residual_second_moment(Y_hat(Y_l[g], X_l[g], Beta_l[g]));
      const int n = static_cast<int>(n_l[g]);
      bool mstep_stable = false;
      for (int sweep = 0; sweep < mstep_max_sweeps; ++sweep) {
        const mat sweep_old = omega;
        for (int j = 0; j < p; ++j) {
          uvec idx = arma::regspace<uvec>(0, p - 1); idx.shed_row(j);
          uvec one(1); one(0) = j;
          const mat sigma_11 = sigma.submat(idx, idx), sigma_12 = sigma.submat(idx, one);
          const mat omega_11_inv = sigma_11 - sigma_12 * sigma_12.t() / sigma(j,j);
          const double s22 = diagonal_second_moment(s(j,j), n, tau);
          const mat omega_12 = Cor_desc(omega_11_inv, s22, omega.submat(idx, one),
                                       s.submat(idx, one), v_0, v_1, r.submat(idx, one), n, inner_tol);
          const double omega_22 = 1.0 / s22 + as_scalar(omega_12.t() * omega_11_inv * omega_12);
          omega(one, idx) = omega_12.t(); omega(idx, one) = omega_12; omega(j,j) = omega_22;
          const mat tmp = omega_11_inv * omega_12;
          sigma(idx, idx) = omega_11_inv + tmp * tmp.t() * s22;
          sigma(one, idx) = -tmp.t() * s22; sigma(idx, one) = -tmp * s22; sigma(j,j) = s22;
        }
        if (relative_change(omega, sweep_old) <= inner_tol) { mstep_stable = true; break; }
      }
      if (!mstep_stable) stop("BPUGM precision M-step reached its sweep limit");
      Omega_l[g] = omega; Sigma_l[g] = sigma;
      if (g == 0) Beta_l[g] = zeros<mat>(p, 1);
      else Beta_l[g] = M_beta(ytx, n_l[g], omega, D);
    }
    const double dc = list_change(Omega_l, omega_old), bc = list_change(Beta_l, beta_old);
    const double rc = list_change(R_l, r_old, true);
    const double tc = iter == 0 ? R_PosInf : relative_change(theta, previous_theta);
    previous_theta = theta;
    change = std::max(std::max(dc, bc), std::max(rc, tc));
    trace(iter,0) = iter + 1; trace(iter,1) = dc; trace(iter,2) = bc;
    trace(iter,3) = rc; trace(iter,4) = tc;
    trace(iter,5) = edge_checksum(r_old); trace(iter,6) = edge_checksum(R_l);
    iterations = iter + 1;
    if (change <= tol) { stable = true; break; }
  }
  const mat stars = E_theta(Beta_l, Omega_l, l_0, l_1, v_0, v_1, p_1, p_2, p_3, p_4);
  if (!stars.is_finite()) stop("Nonfinite final mean-indicator E-step");
  const vec D_out = stars.col(0), theta_out = stars.col(1);
  check_probabilities(theta_out, "final mean-indicator weights");
  const List R_out = E_r_x(Omega_l, Beta_l, R_l, theta_out, v_0, v_1, l_0, l_1, p_1, p_2, p_3, p_4);
  check_probability_list(R_out, "final inclusion weights");
  change = std::max(change, list_change(R_out, R_l, true));
  change = std::max(change, relative_change(theta_out, previous_theta));
  stable = stable && change <= tol;
  List diagnostics = fit_diagnostics(Omega_l, Sigma_l, stable, iterations, change, tol, trace);
  diagnostics["baseline_mean_fixed_zero"] = true;
  return List::create(_["Omega"] = Omega_l, _["R"] = R_out, _["Sigma"] = Sigma_l,
                      _["Beta"] = Beta_l, _["D"] = D_out, _["Theta"] = theta_out,
                      _["diagnostics"] = diagnostics);
}
