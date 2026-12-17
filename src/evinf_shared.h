// Helpers shared between evinf.cpp (the model, ev = "pareto") and gpd.cpp
// (the generalized Pareto EV state, round 14). Defined in evinf.cpp.
#ifndef EVINF_SHARED_H
#define EVINF_SHARED_H

#include <RcppArmadillo.h>

double log_sum_exp2(double a, double b);
void fill_props_row(arma::mat &props, int i, double eta_z, double eta_pl);

// The hurdle zero-truncation term -log(1 - f0) and its derivatives (round9 E.2).
struct hurdle_trunc_derivs {
  double f0, G, dGdmu, dGdalpha, d2Gdmu2, d2Gdmudalpha, d2Gdalpha2;
};
hurdle_trunc_derivs hurdle_trunc_derivs_fun(double mu, double alpha_nb, int family_count);

// The count log-densities and the guarded Newton step (round14 C1: also
// used by gpd.cpp's M-step). No default arguments here: evinf.cpp's
// definitions carry them.
double ell_nb_i_fun(arma::vec beta_nb, double alpha_nb, arma::vec x_nb_ext_i, int y_i, double offset_nb_i);
double ell_pois_i_fun(arma::vec beta_nb, arma::vec x_nb_ext_i, int y_i, double offset_nb_i);
arma::mat safe_newton_step(const arma::mat &H, const arma::mat &g);

#endif
