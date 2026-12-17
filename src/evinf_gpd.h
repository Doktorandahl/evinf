// The generalized Pareto EV state (round 14), defined in gpd.cpp.
#ifndef EVINF_GPD_H
#define EVINF_GPD_H

#include <RcppArmadillo.h>

double log1mexp(double x);
double gpd_log_pmf(double alpha, double kappa, double a, double m);

// d log f and d2 log f in (s, t) = (log alpha, log kappa), see gpd.cpp.
struct gpd_derivs {
  double g_s, g_t, h_ss, h_st, h_tt;
};
gpd_derivs gpd_derivs_fun(double alpha, double kappa, double a, double m);

arma::vec log_lik_gpd_impl(const arma::vec &gamma_z, const arma::vec &gamma_pl,
                           const arma::vec &beta_nb, double alpha_nb,
                           const arma::vec &beta_pl, const arma::vec &c_candidates,
                           const arma::mat &x_mult_z_ext, const arma::mat &x_mult_pl_ext,
                           const arma::mat &x_nb_ext, const arma::mat &x_pl_ext,
                           const arma::vec &y, const arma::vec &offset_nb,
                           const arma::vec &offset_zc, const arma::vec &offset_pl_mult,
                           const arma::vec &w, int family_count, int family_zero,
                           bool has_weights, const arma::mat &x_sc_ext,
                           const arma::vec &beta_sc, const arma::vec &offset_sc);

// The scale design, coefficients and offset of an ev = "gpd" call, from the
// optional (R NULL for ev = "pareto") arguments of the exported functions.
struct gpd_scale_args {
  arma::mat x_sc_ext;
  arma::vec beta_sc, offset_sc;
};
gpd_scale_args gpd_scale_args_from(int n, Rcpp::Nullable<Rcpp::NumericMatrix> x_sc_ext,
                                   Rcpp::Nullable<Rcpp::NumericVector> beta_sc,
                                   Rcpp::Nullable<Rcpp::NumericVector> offset_sc);

#endif
