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

// ---- The log-likelihood (round14 B3) ----------------------------------------
//
// log_lik_fun() and log_lik_profile_fun() (evinf.cpp) branch here on
// family_ev == 1 before touching any Pareto arithmetic, so the ev = "pareto"
// path is untouched (and bit-identical, the identity gate of round 14). The
// state probabilities and the count log-density are the same expressions as
// there; the EV log-pmf is gpd_log_pmf() at
// kappa_i = c_pl * exp(z_i' beta_sc + offset_sc_i), a_i = y_i + (kappa_i - c_pl).
//
// Returns the per-candidate log-likelihoods for c_candidates (log_lik_fun()
// takes element 0 of a length-one call).
arma::vec log_lik_gpd_impl(const arma::vec &gamma_z, const arma::vec &gamma_pl,
                           const arma::vec &beta_nb, double alpha_nb,
                           const arma::vec &beta_pl, const arma::vec &c_candidates,
                           const arma::mat &x_mult_z_ext, const arma::mat &x_mult_pl_ext,
                           const arma::mat &x_nb_ext, const arma::mat &x_pl_ext,
                           const arma::vec &y, const arma::vec &offset_nb,
                           const arma::vec &offset_zc, const arma::vec &offset_pl_mult,
                           const arma::vec &w, int family_count, int family_zero,
                           bool has_weights, const arma::mat &x_sc_ext,
                           const arma::vec &beta_sc, const arma::vec &offset_sc) {
  int n = x_mult_z_ext.n_rows;
  int n_c = c_candidates.n_elem;
  arma::mat props = zeros<mat>(n, 3);
  arma::vec eta_z_vec = x_mult_z_ext * gamma_z + offset_zc;
  arma::vec eta_pl_mult_vec = x_mult_pl_ext * gamma_pl + offset_pl_mult;
  for (int i = 0; i < n; i++) {
    fill_props_row(props, i, eta_z_vec(i), eta_pl_mult_vec(i));
  }
  arma::vec eta_nb_vec = x_nb_ext * beta_nb;
  arma::vec alpha_vec = exp(x_pl_ext * beta_pl);
  // log(kappa_i / c_pl): the scale's linear predictor (C-free).
  arma::vec eta_sc_vec = x_sc_ext * beta_sc + offset_sc;
  double r_nb = (family_count == 0) ? 1 / alpha_nb : 0.0;

  arma::vec ell_nb = zeros<vec>(n);
  for (int i = 0; i < n; i++) {
    double mu_i = exp(eta_nb_vec(i) + offset_nb(i));
    double ell_nb_i;
    if (family_count == 1) {
      ell_nb_i = y(i)*log(mu_i) - mu_i - R::lgammafn(y(i) + 1);
    } else {
      ell_nb_i = -log(y(i) + r_nb) - R::lbeta(y(i) + 1, r_nb);
      ell_nb_i = ell_nb_i - (1/alpha_nb)*log(1 + alpha_nb*mu_i) - y(i)*log(1 + alpha_nb*mu_i) + y(i)*log(alpha_nb) + y(i)*log(mu_i);
    }
    if (family_zero == 1 && y(i) > 0) {
      ell_nb_i = ell_nb_i + hurdle_trunc_derivs_fun(mu_i, alpha_nb, family_count).G;
    }
    ell_nb(i) = ell_nb_i;
  }

  arma::vec loglik = zeros<vec>(n_c);
  for (int g = 0; g < n_c; g++) {
    double c_pl = c_candidates(g);
    double func_val = 0;
    for (int i = 0; i < n; i++) {
      double term;
      if (family_zero == 1 && y(i) == 0) {
        term = log(props(i,0));
      } else if (family_zero == 0 && y(i) == 0) {
        term = log_sum_exp2(log(props(i,0)), log(props(i,1)) + ell_nb(i));
      } else if (y(i) < c_pl) {
        term = log(props(i,1)) + ell_nb(i);
      } else {
        double kappa_i = c_pl * exp(eta_sc_vec(i));
        double a_i = y(i) + (kappa_i - c_pl);
        double ell_ev_i = gpd_log_pmf(alpha_vec(i), kappa_i, a_i);
        term = log_sum_exp2(log(props(i,1)) + ell_nb(i), log(props(i,2)) + ell_ev_i);
      }
      func_val += has_weights ? w(i) * term : term;
    }
    loglik(g) = func_val;
  }
  return loglik;
}

gpd_scale_args gpd_scale_args_from(int n, Rcpp::Nullable<Rcpp::NumericMatrix> x_sc_ext,
                                   Rcpp::Nullable<Rcpp::NumericVector> beta_sc,
                                   Rcpp::Nullable<Rcpp::NumericVector> offset_sc) {
  if (x_sc_ext.isNull() || beta_sc.isNull()) {
    Rcpp::stop("family_ev = 1 (ev = \"gpd\") needs x_sc_ext and beta_sc.");
  }
  gpd_scale_args out;
  out.x_sc_ext = Rcpp::as<arma::mat>(x_sc_ext.get());
  out.beta_sc = Rcpp::as<arma::vec>(beta_sc.get());
  out.offset_sc = offset_sc.isNull() ? arma::vec(n, arma::fill::zeros)
                                     : Rcpp::as<arma::vec>(offset_sc.get());
  if ((int) out.x_sc_ext.n_rows != n || out.x_sc_ext.n_cols != out.beta_sc.n_elem ||
      (int) out.offset_sc.n_elem != n) {
    Rcpp::stop("The scale design, coefficients and offset do not conform.");
  }
  return out;
}
