// The generalized Pareto EV state (round 14), defined in gpd.cpp.
#ifndef EVINF_GPD_H
#define EVINF_GPD_H

#include <RcppArmadillo.h>

double log1mexp(double x);
double gpd_log_pmf(double alpha, double kappa, double a);

#endif
