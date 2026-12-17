// [[Rcpp::depends(RcppArmadillo)]]
// round14 B: the discretised generalized Pareto (GPD) extreme-value state of
// evinf_family(ev = "gpd"). Nothing here is reached by an ev = "pareto" fit.
#include <RcppArmadillo.h>
#include <Rmath.h>
#include "evinf_shared.h"
#include "evinf_gpd.h"
using namespace Rcpp;
using namespace arma;

// ---- The GPD log-pmf (round14 B1) ------------------------------------------
//
// Under evinf_family(ev = "gpd") the extreme-value state, for y >= u (u = C_EV),
// has survivor S(y) = P(Y >= y) = (kappa / a)^alpha with a = y - u + kappa
// (formed as y + (kappa - u), so a = y exactly at kappa = u), so
//
//   f(y)     = (kappa / a)^alpha - (kappa / (a + 1))^alpha
//   log f(y) = alpha * (log kappa - log a) + log1mexp(alpha * log1p(1 / a))
//
//   alpha_i  = exp(x_i' beta_PL)                 (Beta.PL, as for ev = "pareto")
//   kappa_i  = u * exp(z_i' delta + offset_i)    (Beta.Scale)
//
// This is the discretised-Pareto pmf at (C = kappa, y = a): at kappa = u it is
// the ev = "pareto" model. The second term is written with log1p(1 / a) rather
// than the Pareto code's log(y / (y + 1)), which loses about log10(a) digits
// as a grows, and with log1mexp(), which keeps it accurate where
// log(-expm1(-x)) would round off (x beyond ~37). The ev = "pareto" code keeps
// its own form so that its fits stay bit-identical (the round 14 identity
// gate); the two agree to rounding.

// log(1 - exp(-x)) for x > 0, accurate at both ends (Maechler 2012,
// "Accurately computing log(1 - exp(-|a|))"): the expm1 form for small x, the
// log1p form once exp(-x) < 1/2.
double log1mexp(double x) {
  return x > M_LN2 ? log1p(-exp(-x)) : log(-expm1(-x));
}

double gpd_log_pmf(double alpha, double kappa, double a) {
  return alpha * (log(kappa) - log(a)) + log1mexp(alpha * log1p(1.0 / a));
}

// Vectorised over (alpha, kappa, a), recycled to the longest, for tests and
// the R side: a matrix with column "logpmf" (and from round14 B2 the
// derivatives).
//[[Rcpp::export]]
NumericMatrix gpd_derivs_vec(NumericVector alpha, NumericVector kappa, NumericVector a) {
  int n = std::max(alpha.size(), std::max(kappa.size(), a.size()));
  NumericMatrix out(n, 1);
  for (int i = 0; i < n; i++) {
    double al = alpha[i % alpha.size()], k = kappa[i % kappa.size()], ai = a[i % a.size()];
    out(i, 0) = gpd_log_pmf(al, k, ai);
  }
  colnames(out) = CharacterVector::create("logpmf");
  return out;
}
