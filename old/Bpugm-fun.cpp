#include <RcppArmadillo.h>
#include <math.h>
#include <cstring>
#include <R.h>
#include <Rinternals.h>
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
  int n 
){
  int p = Omega_11_inv.n_rows;
  Mat<double> Omega_12_2 = Omega_12;
  for( int iter = 0; iter < 1000; iter++){
    Mat<double> Omega_12_1 = Omega_12;
    for(int i = 0; i<p ; i++){
      double b = n*(as_scalar(Omega_11_inv.row(i)*Omega_12)*Sigma_22- \
                        (Omega_11_inv(i,i)*Omega_12(i))*Sigma_22+S_12(i));
      double a = n*Omega_11_inv(i,i)*Sigma_22;
      double lambda = R_12(i)/v_1 + (1-R_12(i))/v_0;
      Omega_12(i) = SoftThreshold(a,b,lambda);
    }
    
    if((abs(Omega_12_1 - Omega_12)).max() < 0.001) return(Omega_12);
    if(abs(Omega_12).max() > 10) return(Omega_12_2);
  }
  return Omega_12_2;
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
  mat Beta = inv((Theta*n)+D)*Theta*YtX;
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
  
  mat W_1j = dens0_w*(p_1*p_2*pow((1-p_3),k) + p_1*(1-p_2)*(1-p_4) + (1-p_1)*p_2 ) +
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
// Function for obtaining the D matrix and the E-step for theta
// [[Rcpp::export]] 
List E_r_x(List Omega_l,List Beta_l, List Rx_l, Mat<double> Theta, double v_0, double v_1, double l_0, double l_1, double p_1, double p_2, double p_3, double p_4){
  int k = Omega_l.size();
  int p = as<arma::mat>(Omega_l[0]).n_rows;
  
  mat Theta_C = (1-Theta);
    
  mat Theta_i_Theta_j = Theta*Theta.t();
  mat Theta_i_ThetaC_j = Theta*Theta_C.t();
  mat ThetaC_i_Theta_j = Theta_i_ThetaC_j.t();
  mat ThetaC_i_ThetaC_j= Theta_C*Theta_C.t();
  mat H0_Theta_ij = Theta_i_ThetaC_j + ThetaC_i_Theta_j + ThetaC_i_ThetaC_j;
  
  List H0_x(k);
  List H1_x(k);
  List F0_omega_x(k);
  List F1_omega_x(k);
  List F0_b_x(k);
  List F1_b_x(k);
  List S_ij_x(k);
  List R_ij_x(k);
  List R_ij_Cx(k);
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
    H0_x[i] = p_4*as<arma::mat>(F1_omega_x[i])/(p_4*as<arma::mat>(F1_omega_x[i]) + (1-p_4)*as<arma::mat>(F0_omega_x[i]));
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
    R_ij_Cx[0] = as<arma::mat>(Rx_l[1]);
    R_ij_Cx[1] = as<arma::mat>(Rx_l[0]);
  }if (k == 3) {
    aux_w_x = (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2]))*p_3*pow((1-p_3),2)+
      (as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F0_omega_x[2])+
      as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])% as<arma::mat>(F1_omega_x[2])+
      as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])% as<arma::mat>(F1_omega_x[2]))*pow(p_3,2)*(1-p_3);
    R_ij_Cx[0] = as<arma::mat>(Rx_l[1]) % as<arma::mat>(Rx_l[2]);
    R_ij_Cx[1] = as<arma::mat>(Rx_l[0]) % as<arma::mat>(Rx_l[2]);
    R_ij_Cx[2] = as<arma::mat>(Rx_l[0]) % as<arma::mat>(Rx_l[1]);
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
    R_ij_Cx[0] = as<arma::mat>(Rx_l[1]) % as<arma::mat>(Rx_l[2]) % as<arma::mat>(Rx_l[3]);
    R_ij_Cx[1] = as<arma::mat>(Rx_l[0]) % as<arma::mat>(Rx_l[2]) % as<arma::mat>(Rx_l[3]);
    R_ij_Cx[2] = as<arma::mat>(Rx_l[0]) % as<arma::mat>(Rx_l[1]) % as<arma::mat>(Rx_l[3]);
    R_ij_Cx[3] = as<arma::mat>(Rx_l[0]) % as<arma::mat>(Rx_l[1]) % as<arma::mat>(Rx_l[2]);
  }
  
  //mat f1 = pow(p_2,2) * f1_b_all * f1_b_all.t();
  mat fT = (pow(p_2,2) * F1_Bi_Bj) + (p_2*(1-p_2) * (F10_Bi_Bj + F01_Bi_Bj)) + (pow((1-p_2),2) * F0_Bi_Bj) ;
  
  //mat g1_1 = f1 % ((pow(p_3,2) * as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])) + ((1-p_3)*p_3 * as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F1_omega_x[1])) + (p_3 * (1-p_3) * as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F0_omega_x[1])) + (pow(1-p_3,2) * as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])));
  mat g1_1 = F1_omega % ((pow(p_3,k) * pow(p_2,2) * F1_Bi_Bj) + p_4 * ((p_2*(1-p_2) * (F10_Bi_Bj + F01_Bi_Bj)) + (pow((1-p_2),2) * F0_Bi_Bj)));
  mat g1_0 = F0_omega % ((pow((1-p_3),k) * pow(p_2,2) * F1_Bi_Bj) + (1-p_4) * ((p_2*(1-p_2) * (F10_Bi_Bj + F01_Bi_Bj)) + (pow((1-p_2),2) * F0_Bi_Bj)));
  mat g1_2 = p_2 * (F0_Bi_Bj %aux_w_x);
  //mat g1_2 = (fT-f1) % ((p_4 * as<arma::mat>(F1_omega_x[0]) % as<arma::mat>(F1_omega_x[1])) + ( (1-p_4) * as<arma::mat>(F0_omega_x[0]) % as<arma::mat>(F0_omega_x[1])));
  mat g1 = g1_0 + g1_1 + g1_2;
  mat g0 = F0_omega % fT;
  
  mat gamma = p_1 * g1 % (1.0/(p_1 * g1 + (1-p_1) * g0));
  
  for(int i = 0; i < k; i++) {
    R_ij_x[i] = gamma % ((Theta_i_Theta_j % as<arma::mat>(H1_x[i])) + (as<arma::mat>(R_ij_Cx[i]) % as<arma::mat>(H0_x[i]) % H0_Theta_ij));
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
// [[Rcpp::export]] 
// Main Function
List Bpugm(
    List Y_l,
    List X_l,
    List Beta_ini,
    List Omega_ini,
    NumericVector n_l,
    double v_0,
    double v_1,
    double l_0,
    double l_1,
    int maxiter,
    double p_1,
    double p_2,
    double p_3,
    double p_4,
    double tau
){
  // Input:
  //   Y_l: sample covariance matrices
  //   X_l: profile list
  //   n_l: sample sizes of the classes
  //   v_0: spike prior parameter
  //   v_1: slab prior parameter
  //   maxiter: maximum of number of iterations
  //   p_1: parameter of Bernoulli prior on binary latent indicator $\gamma_{ij}$
  //   tau: parameter of exponential prior on diagonal entries of precision matrix
  // 
  //  Return: 
  //    Omega_l: estimated precision matrices
  //    R_l: estimated posterior inclusion probabilities
  //    Sigma_l: estimated covariance matrices
  
  double p = as<arma::mat>(Y_l[0]).n_cols;
  int k = Y_l.size();
  List Sigma_l(k);
  List Omega_l(k);
  List Beta_l(k);
  List YtX_l(k);
  //List S_l(k);
  for(int i = 0; i < k; i++) {
    Sigma_l[i] = eye<mat>(p, p);
    Omega_l[i] = as<arma::mat>(Omega_ini[i]);
    mat X_aux = as<arma::mat>(X_l[i]);
    mat Y_aux = as<arma::mat>(Y_l[i]);
    YtX_l[i] = Y_aux.t()*X_aux;
    Beta_l[i] = as<arma::mat>(Beta_ini[i]);
    //S_l[i] = cov_Y(as<arma::mat>(Y_l[i]));
  }
  
  // Initial R_x
  List R_l = E_step_r_x(Omega_l,p_1, p_3, v_0, v_1);
  
  for(int iter =0; iter<maxiter; iter++){
    // E-step
    // Calculate D and Theta
    mat E_step_theta = E_theta(Beta_l,Omega_l,l_0,l_1, v_0, v_1,p_1,p_2,p_3,p_4);
    vec D = E_step_theta.col(0);
    vec Theta = E_step_theta.col(1);
    
    // Calculate R_x
    List R_l_old = R_l;
    List R_l = E_r_x(Omega_l,Beta_l,R_l_old,Theta,v_0,v_1,l_0,l_1,p_1,p_2,p_3,p_4);
    
    for(int i = 0; i < k; i++) { 
      mat Omega = as<arma::mat>(Omega_l[i]);
      mat Sigma = as<arma::mat>(Sigma_l[i]);
      mat R = as<arma::mat>(R_l[i]);
      mat YtX = as<arma::mat>(YtX_l[i]);
      mat S = arma::mat(cov_Y(Y_hat(Y_l[i],X_l[i],Beta_l[i])));
      int n = n_l[i];
      
      for(int o=0; o<5; o++){
        // M-step
        for(int i = 0; i<p; i++){
          
          uvec idx(p);
          std::iota(std::begin(idx),std::end(idx),0);
          idx.shed_row(i);
          
          uvec indice(1);
          indice << i;
          Mat<double> Sigma_11 = Sigma.submat(idx, idx);
          
          Mat<double> Sigma_12 = Sigma.submat(idx, indice);
          double Sigma_22 = Sigma(i,i);
  
          
          Mat<double> Omega_12 = Omega.submat(idx, indice);
          Mat<double> Omega_11 = Omega(idx,idx);
          double Omega_22 = Omega(i,i);
          
          Mat<double> R_12 = R.submat(idx, indice);
          Mat<double> S_12 = S.submat(idx, indice);
          
          Mat<double> Omega_11_inv = Sigma_11 - Sigma_12*Sigma_12.t()/Sigma_22;
          Sigma_22 = S(i,i) + 2/n*tau;
          Omega_12 = Cor_desc(Omega_11_inv, Sigma_22, Omega_12, S_12, v_0, v_1, R_12, n);
          Omega_22 = 1.0/Sigma_22 + as_scalar(Omega_12.t()*Omega_11_inv*Omega_12);
  
          Omega(indice, idx) = Omega_12.t();
          Omega(idx, indice) = Omega_12;
          Omega(i,i) = Omega_22;
          
          double tmp = as_scalar(Omega_22 - Omega_12.t()*Omega_11_inv*Omega_12);
          Mat<double> tmp1 = Omega_11_inv *  Omega_12;
          Sigma_11 = Omega_11_inv + tmp1 * tmp1.t()/tmp;
          Sigma_12 = -tmp1/tmp;
          
          Sigma(idx,idx) = Sigma_11;
          Sigma(indice, idx) = Sigma_12.t();
          Sigma(idx, indice) = Sigma_12;
          Sigma(i,i)  = Sigma_22;
        }
      }
      Omega_l[i] = Omega;
      Sigma_l[i] = Sigma;
      R_l[i] = R;
      if (i == 0) {
        Beta_l[i] =zeros<mat>(p, 1);
      }else{
        Beta_l[i] = M_beta(YtX, n_l[i],Omega,D);
      }
    }
  }
  // Calculate R_x
  mat E_step_theta = E_theta(Beta_l,Omega_l,l_0,l_1, v_0, v_1,p_1,p_2,p_3,p_4);
  vec D_out = E_step_theta.col(0);
  vec Theta_out = E_step_theta.col(1);
  List R_l_old = R_l;
  List R_l_out = E_r_x(Omega_l,Beta_l,R_l_old,Theta_out,v_0,v_1,l_0,l_1,p_1,p_2,p_3,p_4);
  
  List returnlist;
  returnlist["Omega"] = Omega_l;
  returnlist["R"] = R_l_out;
  returnlist["Sigma"] = Sigma_l;
  returnlist["Beta"] = Beta_l;
  returnlist["D"] = D_out;
  returnlist["Theta"] = Theta_out;

  return returnlist;
  
}

