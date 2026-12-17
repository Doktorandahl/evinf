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

// ---- Exact derivatives (round14 B2) -----------------------------------------
//
// Exact gradient and Hessian of log f with respect to s = log alpha and
// t = log kappa (round14 B2). The coefficients enter as s = x' beta_PL and
// t = log u + z' delta + offset, so d/d beta_PL = x d/ds and d/d delta =
// z d/dt, and the coefficient Hessian blocks are x x' H_ss, x z' H_st and
// z z' H_tt.
//
// Derivation. Write f = exp(phi_1) - exp(phi_2) with
//   phi_1 = alpha (t - log a),   phi_2 = alpha (t - log b),   b = a + 1,
// where a = y - u + e^t and b both move one-for-one with kappa = e^t. For a
// signed sum of exponentials, log f = log sum_j s_j exp(phi_j) (s_1 = 1,
// s_2 = -1), with the weights w_j = s_j exp(phi_j) / f (w_1 + w_2 = 1),
//   d log f        = sum_j w_j d phi_j
//   d2 log f       = sum_j w_j (d2 phi_j + d phi_j d phi_j') - (d log f)(d log f)'
//                  = sum_j w_j d2 phi_j + w_1 w_2 (d phi_1 - d phi_2)(d phi_1 - d phi_2)'
// (the last line because, for two points with w_1 + w_2 = 1,
// sum w_j u_j v_j - (sum w_j u_j)(sum w_j v_j) = w_1 w_2 (u_1 - u_2)(v_1 - v_2)).
// With r = exp(phi_2 - phi_1) = (a / b)^alpha = exp(-alpha D), D = log1p(1/a),
// and rho = r / (1 - r):  w_1 = 1 + rho, w_2 = -rho, w_1 w_2 = -rho (1 + rho),
// and sum_j w_j g_j = g_1 + rho (g_1 - g_2) for any g.
//
// With q_1 = kappa / a, q_2 = kappa / b (so q_1 - q_2 = kappa / (a b)) and
// L_1 = log kappa - log a, the partial derivatives of phi_j are
//   d phi_j / ds      = alpha L_j            d2 phi_j / ds2    = alpha L_j
//   d phi_j / dt      = alpha (1 - q_j)      d2 phi_j / ds dt  = alpha (1 - q_j)
//                                            d2 phi_j / dt2    = -alpha q_j (1 - q_j)
// (d/dt log a = kappa / a = q_1, d/dt q_1 = q_1 (1 - q_1)), with
// L_1 - L_2 = D, (1 - q_1) - (1 - q_2) = -(q_1 - q_2) and
// q_1 (1 - q_1) - q_2 (1 - q_2) = (q_1 - q_2)(1 - q_1 - q_2). Hence
//   g_s  = alpha (L_1 + rho D)
//   g_t  = alpha ((1 - q_1) - rho kappa / (a b))
//   H_ss = g_s                                     - rho (1 + rho) (alpha D)^2
//   H_st = g_t                                     + rho (1 + rho) (alpha D)(alpha kappa / (a b))
//   H_tt = -alpha (q_1 (1 - q_1) + rho kappa / (a b) (1 - q_1 - q_2))
//                                                  - rho (1 + rho) (alpha kappa / (a b))^2
// Every difference is formed analytically (D = log1p(1/a), kappa / (a b)), so
// nothing cancels when a is large or alpha small (r -> 1, rho -> infinity:
// rho * D and rho (1 + rho) D^2 stay O(1/alpha) and O(1/alpha^2)). g_s and
// H_ss are the exact-Pareto block's alpha * dl/dalpha and
// alpha * dl/dalpha + alpha^2 * d2l/dalpha2 at (C = kappa, y = a).
// g_t is the plan's d log f / d kappa times kappa (plan §1):
//   alpha + alpha kappa (b^-(alpha+1) - a^-(alpha+1)) / (a^-alpha - b^-alpha).
gpd_derivs gpd_derivs_fun(double alpha, double kappa, double a) {
  double b = a + 1.0;
  double D = log1p(1.0 / a);
  double x = alpha * D;
  double rho = exp(-x) / (-expm1(-x));
  double w12 = -rho * (1.0 + rho);
  double L1 = log(kappa) - log(a);
  double q1 = kappa / a;
  double q2 = kappa / b;
  double dq = kappa / (a * b);
  double ds = x;              // d phi_1/ds - d phi_2/ds
  double dt = -alpha * dq;    // d phi_1/dt - d phi_2/dt
  gpd_derivs out;
  out.g_s = alpha * (L1 + rho * D);
  out.g_t = alpha * ((1.0 - q1) - rho * dq);
  out.h_ss = out.g_s + w12 * ds * ds;
  out.h_st = out.g_t + w12 * ds * dt;
  out.h_tt = -alpha * (q1 * (1.0 - q1) + rho * dq * (1.0 - q1 - q2)) + w12 * dt * dt;
  return out;
}

// Vectorised over (alpha, kappa, a), recycled to the longest, for tests and
// the R side: a matrix with columns logpmf, g_s, g_t, h_ss, h_st, h_tt.
//[[Rcpp::export]]
NumericMatrix gpd_derivs_vec(NumericVector alpha, NumericVector kappa, NumericVector a) {
  int n = std::max(alpha.size(), std::max(kappa.size(), a.size()));
  NumericMatrix out(n, 6);
  for (int i = 0; i < n; i++) {
    double al = alpha[i % alpha.size()], k = kappa[i % kappa.size()], ai = a[i % a.size()];
    gpd_derivs d = gpd_derivs_fun(al, k, ai);
    out(i, 0) = gpd_log_pmf(al, k, ai);
    out(i, 1) = d.g_s;
    out(i, 2) = d.g_t;
    out(i, 3) = d.h_ss;
    out(i, 4) = d.h_st;
    out(i, 5) = d.h_tt;
  }
  colnames(out) = CharacterVector::create("logpmf", "g_s", "g_t", "h_ss", "h_st", "h_tt");
  return out;
}
