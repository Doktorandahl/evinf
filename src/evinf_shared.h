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

#endif
