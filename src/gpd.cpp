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
//            = -alpha * log1p(m / kappa) + log1mexp(alpha * log1p(1 / a)),
//   m = y - u,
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

// m = y - u, so a = m + kappa and log kappa - log a = -log1p(m / kappa),
// which keeps its precision when m is small next to kappa (log kappa - log a
// would cancel there).
double gpd_log_pmf(double alpha, double kappa, double a, double m) {
  return -alpha * log1p(m / kappa) + log1mexp(alpha * log1p(1.0 / a));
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
// These are the formulas as derived; evaluated as written they cancel
// catastrophically when x = alpha D is small (alpha near 1e-3 with a near
// 1e6 makes rho ~ 1/x ~ 1e9 multiply terms that cancel to O(1)), losing up to
// 7 digits of H_ss and H_st (round14 B4, against Rmpfr). So they are
// rearranged, exactly, in terms of
//   B(x)   = x / expm1(x) = rho x                  (B(0) = 1)
//   phi(x) = x B'(x) = B - rho (1 + rho) x^2       (phi(0) = 0, phi < 0)
//   E      = kappa / (a b D) = alpha rho kappa / (a b) / B
//   m      = y - u = a - kappa (passed exactly, not formed from a - kappa)
// using alpha rho = B / D and rho (1 + rho) x^2 = B - phi:
//   g_s  = alpha L_1 + B
//   g_t  = alpha m / a - B E
//   H_ss = alpha L_1 + phi                          (both terms <= 0)
//   H_st = alpha m / a - phi E                      (both terms >= 0)
//   H_tt = -alpha q_1 m / a - B E G + phi E^2       (all three <= 0)
// with G = 1 - q_1 - q_2 + E = (a (m + 1) - kappa / 2 + kappa c(a)) / (a b)
// > 0 and c(a) = 1 / D - a - 1/2. Within each Hessian entry the terms share a
// sign, so nothing cancels; only the gradient (which is zero at the optimum)
// is a genuine difference. phi comes from its Bernoulli series for small x
// and c(a) from the Gregory series of 1 / log1p(t) for large a, the two
// places where their closed forms cancel. g_s and H_ss are the exact-Pareto
// block's alpha * dl/dalpha and alpha * dl/dalpha + alpha^2 * d2l/dalpha2 at
// (C = kappa, y = a). g_t is the plan's d log f / d kappa times kappa (plan
// §1): alpha + alpha kappa (b^-(alpha+1) - a^-(alpha+1)) / (a^-alpha - b^-alpha).

// phi(x) = x B'(x) = x / expm1(x) - x^2 e^x / expm1(x)^2 for x > 0.
static double gpd_phi(double x) {
  if (x < 0.1) {
    // x B'(x) with B(x) = sum B_n x^n / n!: -x/2 + x^2/6 - x^4/180 +
    // x^6/5040 - x^8/151200 (next term < 1e-15 relative at x = 0.1).
    double x2 = x * x;
    return x * (-0.5 + x * (1.0 / 6.0 + x2 * (-1.0 / 180.0 + x2 * (1.0 / 5040.0 - x2 / 151200.0))));
  }
  double em1 = expm1(x);
  return (x / em1) * (1.0 - x / (-expm1(-x)));
}

// c(a) = 1 / log1p(1 / a) - a - 1/2 for a > 0.
static double gpd_gregory_c(double a) {
  if (a > 50.0) {
    // Gregory coefficients: 1 / log(1 + t) = 1/t + 1/2 - t/12 + t^2/24
    // - 19 t^3/720 + 3 t^4/160 - 863 t^5/60480 + 275 t^6/24192 - ...
    double t = 1.0 / a;
    return t * (-1.0 / 12.0 + t * (1.0 / 24.0 + t * (-19.0 / 720.0 + t * (3.0 / 160.0 +
           t * (-863.0 / 60480.0 + t * 275.0 / 24192.0)))));
  }
  return 1.0 / log1p(1.0 / a) - a - 0.5;
}

gpd_derivs gpd_derivs_fun(double alpha, double kappa, double a, double m) {
  double b = a + 1.0;
  double D = log1p(1.0 / a);
  double x = alpha * D;
  double B = x / expm1(x);
  double phi = gpd_phi(x);
  double L1 = -log1p(m / kappa);             // log kappa - log a
  double one_m_q1 = m / a;                 // 1 - q_1
  double q1 = kappa / a;
  double E = kappa / (a * b * D);
  double G = (a * (m + 1.0) - 0.5 * kappa + kappa * gpd_gregory_c(a)) / (a * b);
  gpd_derivs out;
  out.g_s = alpha * L1 + B;
  out.g_t = alpha * one_m_q1 - B * E;
  out.h_ss = alpha * L1 + phi;
  out.h_st = alpha * one_m_q1 - phi * E;
  out.h_tt = -alpha * q1 * one_m_q1 - B * E * G + phi * E * E;
  return out;
}

// Vectorised over (alpha, kappa, m = y - u), recycled to the longest, for
// tests and the R side: a matrix with columns logpmf, g_s, g_t, h_ss, h_st,
// h_tt, at a = m + kappa.
//[[Rcpp::export]]
NumericMatrix gpd_derivs_vec(NumericVector alpha, NumericVector kappa, NumericVector m) {
  int n = std::max(alpha.size(), std::max(kappa.size(), m.size()));
  NumericMatrix out(n, 6);
  for (int i = 0; i < n; i++) {
    double al = alpha[i % alpha.size()], k = kappa[i % kappa.size()], mi = m[i % m.size()];
    double ai = mi + k;
    gpd_derivs d = gpd_derivs_fun(al, k, ai, mi);
    out(i, 0) = gpd_log_pmf(al, k, ai, mi);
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
        double ell_ev_i = gpd_log_pmf(alpha_vec(i), kappa_i, a_i, y(i) - c_pl);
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
