// The generalized Pareto EV state (round 14), defined in gpd.cpp.
#ifndef EVINF_GPD_H
#define EVINF_GPD_H

#include <RcppArmadillo.h>

double log1mexp(double x);
double gpd_log_pmf(double alpha, double kappa, double a);

// d log f and d2 log f in (s, t) = (log alpha, log kappa), see gpd.cpp.
struct gpd_derivs {
  double g_s, g_t, h_ss, h_st, h_tt;
};
gpd_derivs gpd_derivs_fun(double alpha, double kappa, double a);

#endif
