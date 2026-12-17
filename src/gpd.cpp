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
                           const arma::vec &beta_sc, const arma::vec &offset_sc,
                           const arma::vec *sc_shift, int sc_int) {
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
  arma::vec eta_sc_g;
  for (int g = 0; g < n_c; g++) {
    double c_pl = c_candidates(g);
    double func_val = 0;
    // round15 0.2: with sc_shift, candidate g's scale intercept (column
    // sc_int) is shifted by sc_shift(g), and the linear predictor formed
    // exactly as log_lik_fun() forms it at the shifted coefficients.
    const arma::vec *eta_sc = &eta_sc_vec;
    if (sc_shift != nullptr) {
      arma::vec b = beta_sc;
      b(sc_int) = b(sc_int) + (*sc_shift)(g);
      eta_sc_g = x_sc_ext * b + offset_sc;
      eta_sc = &eta_sc_g;
    }
    for (int i = 0; i < n; i++) {
      double term;
      if (family_zero == 1 && y(i) == 0) {
        term = log(props(i,0));
      } else if (family_zero == 0 && y(i) == 0) {
        term = log_sum_exp2(log(props(i,0)), log(props(i,1)) + ell_nb(i));
      } else if (y(i) < c_pl) {
        term = log(props(i,1)) + ell_nb(i);
      } else {
        double kappa_i = c_pl * exp((*eta_sc)(i));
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

// round15 0.2 (D14): the ev = "gpd" profile log-likelihood over the
// candidates under the absolute-kappa convention. Candidate g's scale
// coefficients are beta_sc with the intercept (0-based column sc_int)
// shifted by sc_shift(g); with sc_shift(g) = log(C_par / C_g) every
// observation keeps the absolute scale kappa_i it has at C_par, where
// log_lik_profile_fun() keeps kappa_i / C fixed instead. Equal, bit for bit,
// to log_lik_fun() at each shifted coefficient vector.
//[[Rcpp::export]]
arma::vec log_lik_profile_gpd_shift(arma::vec gamma_z, arma::vec gamma_pl, arma::vec beta_nb,
                                    double alpha_nb, arma::vec beta_pl,
                                    arma::vec c_candidates, arma::mat x_mult_z_ext,
                                    arma::mat x_mult_pl_ext, arma::mat x_nb_ext,
                                    arma::mat x_pl_ext, arma::vec y, arma::vec offset_nb,
                                    arma::vec offset_zc, arma::vec offset_pl_mult,
                                    arma::vec w, int family_count, int family_zero,
                                    bool has_weights, arma::mat x_sc_ext, arma::vec beta_sc,
                                    arma::vec offset_sc, int sc_int, arma::vec sc_shift) {
  if (sc_shift.n_elem != c_candidates.n_elem) {
    Rcpp::stop("sc_shift needs one value per candidate.");
  }
  if (sc_int < 0 || sc_int >= (int) beta_sc.n_elem) {
    Rcpp::stop("sc_int is not a column of the scale design.");
  }
  return log_lik_gpd_impl(gamma_z, gamma_pl, beta_nb, alpha_nb, beta_pl, c_candidates,
                          x_mult_z_ext, x_mult_pl_ext, x_nb_ext, x_pl_ext, y,
                          offset_nb, offset_zc, offset_pl_mult, w, family_count,
                          family_zero, has_weights, x_sc_ext, beta_sc, offset_sc,
                          &sc_shift, sc_int);
}

// ---- The M-step (round14 C1) ------------------------------------------------

// log_lik_fun()'s value for an ev = "gpd" fit at one C_EV, from inside the
// C++ (the M-step's before/after values).
double ll_gpd(const arma::vec &gamma_z, const arma::vec &gamma_pl, const arma::vec &beta_nb,
              double alpha_nb, const arma::vec &beta_pl, double c_pl,
              const arma::mat &x_mult_z_ext, const arma::mat &x_mult_pl_ext,
              const arma::mat &x_nb_ext, const arma::mat &x_pl_ext, const arma::vec &y,
              const arma::vec &offset_nb, const arma::vec &offset_zc,
              const arma::vec &offset_pl_mult, const arma::vec &w, int family_count,
              int family_zero, bool has_weights, const arma::mat &x_sc_ext,
              const arma::vec &beta_sc, const arma::vec &offset_sc) {
  arma::vec c_one(1);
  c_one(0) = c_pl;
  return log_lik_gpd_impl(gamma_z, gamma_pl, beta_nb, alpha_nb, beta_pl, c_one,
                          x_mult_z_ext, x_mult_pl_ext, x_nb_ext, x_pl_ext, y,
                          offset_nb, offset_zc, offset_pl_mult, w, family_count,
                          family_zero, has_weights, x_sc_ext, beta_sc, offset_sc)(0);
}

// Newton step -H_mod^{-1} g for the joint (beta_PL, beta_Scale) block, with
// H_mod the negative definite modification of H: its eigenvalues replaced
// by -max(|lambda|, 1e-8 max |lambda|) (the absolute-value modification,
// Nocedal & Wright §3.4). Where H is negative definite this is the plain
// Newton step; elsewhere it is still an ascent direction for Q. NA if the
// eigendecomposition fails, as safe_newton_step() does.
arma::mat gpd_newton_step(const arma::mat &H, const arma::mat &g) {
  arma::vec lambda;
  arma::mat V;
  arma::mat Hs = 0.5 * (H + H.t());
  if (!arma::eig_sym(lambda, V, Hs) || !lambda.is_finite()) {
    arma::mat out(g.n_rows, g.n_cols);
    out.fill(NA_REAL);
    return out;
  }
  double lmax = arma::abs(lambda).max();
  if (lmax <= 0) {
    return arma::zeros<arma::mat>(g.n_rows, g.n_cols);
  }
  arma::vec mod = -arma::max(arma::abs(lambda), arma::vec(lambda.n_elem).fill(1e-8 * lmax));
  return -V * arma::diagmat(1.0 / mod) * V.t() * g;
}

// round14 C1: the M-step of an ev = "gpd" fit. update_bfgs_fun()
// (evinf.cpp) returns here on family_ev == 1 before any Pareto arithmetic.
// Derived (mechanically, in round 14) from update_bfgs_fun(): the count and
// multinomial blocks are that function's, verbatim; the E-step uses the GPD
// density, every log-likelihood is the GPD one (ll_gpd()), and the Pareto
// block is replaced by the joint (beta_PL, beta_Scale) block below. A change
// to the count or multinomial blocks there must be made here too. (A copy
// rather than shared code so that the ev = "pareto" function stays
// untouched, the identity gate of round 14; merging the two is a round 15
// item.)
List update_bfgs_gpd(arma::vec gamma_z_in, arma::vec gamma_pl_in, arma::vec beta_nb_in,
                      double alpha_nb_in, arma::vec beta_pl_in, double c_pl,
                      arma::mat x_mult_z_ext, arma::mat x_mult_pl_ext, arma::mat x_nb_ext,
                      arma::mat x_pl_ext, arma::vec y, double max_upd_par, int no_m_bfgs_steps,
                      arma::vec offset_nb, arma::vec offset_zc, arma::vec offset_pl_mult,
                      arma::vec w, int family_count, bool exact_pl, int family_zero,
                      bool has_weights, const arma::mat &x_sc_ext, arma::vec beta_sc_in,
                      const arma::vec &offset_sc, double kappa_floor, bool fix_scale,
                      double kappa_ceiling){

  int n = x_mult_z_ext.n_rows;
  int n_mult_z = x_mult_z_ext.n_cols;
  int n_mult_pl = x_mult_pl_ext.n_cols;
  int n_nb = x_nb_ext.n_cols;
  int n_pl = x_pl_ext.n_cols;
  arma::mat props = zeros<mat>(n,3) ;

  arma::vec gamma_z_old = gamma_z_in;
  arma::vec gamma_z_after_bfgs = gamma_z_in;
  arma::vec gamma_pl_old = gamma_pl_in;
  arma::vec beta_nb_old = beta_nb_in;
  arma::vec beta_nb_after_bfgs = beta_nb_in;
  double alpha_nb_old = alpha_nb_in;
// double alpha_nb_after_bfgs = alpha_nb_in;
  arma::vec beta_pl_old = beta_pl_in;
  arma::vec beta_pl_after_bfgs = beta_pl_in;


  // round8 A.3: precomputed linear predictor instead of trans(X.submat(i,...))
  // per row (same pattern as ll_gpd()). round9 D.1: offsets enter
  // additively, same as ll_gpd()/log_lik_profile_fun() above.
  arma::vec eta_z_vec0 = x_mult_z_ext * gamma_z_old + offset_zc;
  arma::vec eta_pl_mult_vec0 = x_mult_pl_ext * gamma_pl_old + offset_pl_mult;
  for(int i=0; i<n; i++){
    fill_props_row(props, i, eta_z_vec0(i), eta_pl_mult_vec0(i));
  }

  arma::mat resp = zeros<mat>(n,3);
  // round14 C1: the EV state's density is the GPD at the current
  // (beta_pl, beta_sc).
  arma::vec alpha_e_vec = exp(x_pl_ext * beta_pl_old);
  arma::vec kappa_e_vec = c_pl * exp(x_sc_ext * beta_sc_in + offset_sc);
  double marginal_yx_i = 0;

  for (int i=0; i<n; i++){
  // Marginal probability mass function of y and x (sum over components) - marginal._x_i
    if(y(i)==0){
      // round9 E.2: under a hurdle zero process the count state cannot
      // produce y=0 at all (it's zero-truncated), so the posterior is
      // degenerate -- forced to the zero state, not derived from a
      // props/density ratio.
      if (family_zero == 1) {
        resp(i,0) = 1;
        resp(i,1) = 0;
        resp(i,2) = 0;
      } else {
        double d_nb = (family_count == 1)
          ? exp(ell_pois_i_fun(beta_nb_old,trans(x_nb_ext.submat(i,0,i,n_nb-1)),y(i),offset_nb(i)))
          : exp(ell_nb_i_fun(beta_nb_old,alpha_nb_old,trans(x_nb_ext.submat(i,0,i,n_nb-1)),y(i),offset_nb(i)));
        marginal_yx_i = props(i,0) + props(i,1)*d_nb;
        resp(i,0) = props(i,0)/marginal_yx_i;
        resp(i,1) = props(i,1)*d_nb/marginal_yx_i;
        resp(i,2) = 0;
      }
    }else if(y(i)>0 && y(i)<c_pl){
      resp(i,0) = 0;
      resp(i,1) = 1;
      resp(i,2) = 0;
    }else if(y(i)>=c_pl){
      double d_nb = (family_count == 1)
        ? exp(ell_pois_i_fun(beta_nb_old,trans(x_nb_ext.submat(i,0,i,n_nb-1)),y(i),offset_nb(i)))
        : exp(ell_nb_i_fun(beta_nb_old,alpha_nb_old,trans(x_nb_ext.submat(i,0,i,n_nb-1)),y(i),offset_nb(i)));
      if (family_zero == 1) {
        // round9 E.2: the count state's emission density is zero-truncated
        // (f_count(y)/(1-f0)); exp(G) = 1/(1-f0).
        double mu_i = exp((trans(beta_nb_old)*trans(x_nb_ext.submat(i,0,i,n_nb-1))).eval()(0,0) + offset_nb(i));
        d_nb = d_nb * exp(hurdle_trunc_derivs_fun(mu_i, alpha_nb_old, family_count).G);
      }
      double d_pl = exp(gpd_log_pmf(alpha_e_vec(i), kappa_e_vec(i),
                                    y(i) + (kappa_e_vec(i) - c_pl), y(i) - c_pl));
      marginal_yx_i = props(i,1)*d_nb  + props(i,2)*d_pl;
      resp(i,0) = 0;
      resp(i,1) = props(i,1)*d_nb/marginal_yx_i;
      resp(i,2) = props(i,2)*d_pl/marginal_yx_i;
    }
  }

  //Calculate function value before the algorithm starts
  double func_val_before_bfgs = ll_gpd(gamma_z_in,gamma_pl_in,beta_nb_in,alpha_nb_in,beta_pl_in,c_pl,x_mult_z_ext,x_mult_pl_ext,x_nb_ext,x_pl_ext,y,offset_nb,offset_zc,offset_pl_mult,w,family_count,family_zero,has_weights,x_sc_ext,beta_sc_in,offset_sc);

  arma::mat d2Qdtheta2_nb = zeros<mat>(n_nb+1,n_nb+1);
  arma::mat dQdtheta_nb = zeros<mat>(n_nb+1,1);
  double maxabschange = 0;
  arma::mat change_nb_bfgs = zeros<mat>(n_nb+1,1);
  arma::mat d2Qdbeta2_pl = zeros<mat>(n_pl,n_pl);
  arma::mat dQdbeta_pl = zeros<mat>(n_pl,1);
  arma::mat change_pl_bfgs = zeros<mat>(n_pl,1);
  arma::mat dQdgamma_z = zeros<mat>(n_mult_z,1);
  arma::mat d2Qdgamma2_z = zeros<mat>(n_mult_z,n_mult_z);
  arma::mat change_mult_z_bfgs = zeros<mat>(n_mult_z,1);
  arma::mat dQdgamma_pl = zeros<mat>(n_mult_pl,1);
  arma::mat d2Qdgamma2_pl = zeros<mat>(n_mult_pl,n_mult_pl);
  arma::mat change_mult_pl_bfgs = zeros<mat>(n_mult_pl,1);



  //Update beta_nb and alpha_nb with BFGS
  // round8 A.3: the per-row loop rebuilt mu_i (via a fresh submat/trans) and
  // allocated a new gradient/Hessian block on every row, every sub-iteration,
  // by calling delldtheta_nb_i_fun()/d2elldtheta2_nb_i_fun(). Precompute the
  // linear predictor and the per-row weights in one pass, then accumulate the
  // beta block as X'w (gradient) and X' diag(w) X (Hessian) -- the digamma/
  // trigamma alpha terms (A.2, including its y <= 30 loop fallback) are
  // scalar and still computed per row, but with no matrix allocation.
  for(int i_bfgs=1; i_bfgs<=no_m_bfgs_steps; i_bfgs++){
    arma::vec eta_nb_i = x_nb_ext * beta_nb_old;
    arma::vec mu_vec = exp(eta_nb_i + offset_nb);

    arma::vec grad_beta, H_cross;
    arma::mat H_beta;
    double grad_alpha = 0.0, H_alpha = -1.0;

    if (family_count == 1) {
      // round9 E.1: Poisson count state -- no dispersion parameter. Score
      // X'(w*resp*(y-mu)), Hessian -X' diag(w*resp*mu) X: simpler and
      // better conditioned than the NB block below (no digamma, no
      // dispersion row/col). grad_alpha/H_cross stay 0 and H_alpha stays a
      // decoupled -1, so the Newton system is block-diagonal and the
      // alpha coordinate's step is exactly 0 every time -- alpha_nb_old
      // never moves, and R drops it from par.all entirely for this family.
      arma::vec b_grad = y - mu_vec;
      arma::vec b_hess = -mu_vec;
      if (family_zero == 1) {
        // round9 E.2: hurdle correction -- the count state's emission
        // density is zero-truncated for y>0; resp.col(1) is already
        // exactly 0 for y=0 rows (forced in the E-step above), so this
        // addition only affects rows that actually contribute to this
        // block.
        for (int i = 0; i < n; i++) {
          hurdle_trunc_derivs hd = hurdle_trunc_derivs_fun(mu_vec(i), alpha_nb_old, family_count);
          b_grad(i) += hd.dGdmu * mu_vec(i);
          b_hess(i) += hd.d2Gdmu2 * mu_vec(i) * mu_vec(i) + hd.dGdmu * mu_vec(i);
        }
      }
      // round10 0.5: has_weights guards the multiply, see ll_gpd() above.
      // Armadillo's %/eGlue expression templates give the two ternary
      // branches different C++ types, so this is an if/else into a
      // concrete arma::vec rather than a ?: expression.
      arma::vec w_beta, w_hess_beta;
      if (has_weights) {
        w_beta = w % resp.col(1) % b_grad;
        w_hess_beta = w % resp.col(1) % b_hess;
      } else {
        w_beta = resp.col(1) % b_grad;
        w_hess_beta = resp.col(1) % b_hess;
      }
      grad_beta = trans(x_nb_ext) * w_beta;
      H_beta = trans(x_nb_ext) * (x_nb_ext.each_col() % w_hess_beta);
      H_cross = zeros<vec>(n_nb);
    } else {
      arma::vec one_plus_am = 1 + alpha_nb_old*mu_vec;

      arma::vec b_grad = (y - mu_vec) / one_plus_am;
      arma::vec b_hess = -1.0*mu_vec % (1 + alpha_nb_old*y) / arma::square(one_plus_am);
      arma::vec b2_hess = -1.0*mu_vec % (y - mu_vec) / arma::square(one_plus_am);

      double r_nb = 1 / alpha_nb_old;
      arma::vec delldalpha_vec(n), d2elldalpha2_vec(n);
      for (int i=0; i<n; i++){
        double mu_i = mu_vec(i);
        double oam_i = one_plus_am(i);
        int yi = (int) y(i);

        // audit0.10 §1.11 / round8 A.2: digamma(y+r)-digamma(r) is exactly 0 at
        // y=0 (same argument on both sides), so this one formula covers both
        // branches of the original delldtheta_nb_i_fun().
        double sum_inv = R::digamma(y(i) + r_nb) - R::digamma(r_nb);
        delldalpha_vec(i) = (log(oam_i) - sum_inv)/(alpha_nb_old*alpha_nb_old) + (y(i)-mu_i)/(alpha_nb_old*oam_i);

        // round9 0.4 (review §4): the cancellation this closed form suffers
        // from is governed by alpha*y, not y alone -- see the comment at the
        // matching guard in d2elldtheta2_nb_i_fun() above for the
        // verification grid and the alpha_nb_old * y(i) <= 0.1 cutoff.
        double loop_term = 0;
        if (alpha_nb_old * y(i) > 0.1) {
          loop_term = y(i)/(alpha_nb_old*alpha_nb_old)
            - (2/(alpha_nb_old*alpha_nb_old*alpha_nb_old))*sum_inv
            + (1/(alpha_nb_old*alpha_nb_old*alpha_nb_old*alpha_nb_old))*(R::trigamma(r_nb) - R::trigamma(y(i)+r_nb));
        } else if (yi > 0) {
          for (int j=0; j<yi; j++) {
            loop_term += (j/(1+alpha_nb_old*j))*(j/(1+alpha_nb_old*j));
          }
        }
        d2elldalpha2_vec(i) = -loop_term - 2/(alpha_nb_old*alpha_nb_old*alpha_nb_old)*log(oam_i)
          + (2/(alpha_nb_old*alpha_nb_old))*mu_i/oam_i + (y(i)+r_nb)*mu_i*mu_i/(oam_i*oam_i);

        if (family_zero == 1) {
          // round9 E.2: hurdle correction, same rationale as the Poisson
          // block above -- resp.col(1) is 0 for y=0 rows, so this addition
          // is inert there regardless.
          hurdle_trunc_derivs hd = hurdle_trunc_derivs_fun(mu_i, alpha_nb_old, family_count);
          b_grad(i) += hd.dGdmu * mu_i;
          b_hess(i) += hd.d2Gdmu2 * mu_i * mu_i + hd.dGdmu * mu_i;
          b2_hess(i) += hd.d2Gdmudalpha * mu_i;
          delldalpha_vec(i) += hd.dGdalpha;
          d2elldalpha2_vec(i) += hd.d2Gdalpha2;
        }
      }

      // round9 D.2: w (the frequency/analytic weight, distinct from the
      // w_* local names below which predate it) multiplies resp the same
      // way throughout -- score = X'(w*resp*u), Hessian = -X' diag(w*resp*v) X.
      // round10 0.5: has_weights guards the multiply, see ll_gpd() above.
      // (if/else into concrete arma::vec, not ?: -- see the Poisson block's
      // comment above on why.)
      arma::vec w_beta, w_hess_beta, w_hess_cross;
      if (has_weights) {
        w_beta = w % resp.col(1) % b_grad;
        grad_alpha = arma::sum(w % resp.col(1) % delldalpha_vec);
        w_hess_beta = w % resp.col(1) % b_hess;
        w_hess_cross = w % resp.col(1) % b2_hess;
        H_alpha = arma::sum(w % resp.col(1) % d2elldalpha2_vec);
      } else {
        w_beta = resp.col(1) % b_grad;
        grad_alpha = arma::sum(resp.col(1) % delldalpha_vec);
        w_hess_beta = resp.col(1) % b_hess;
        w_hess_cross = resp.col(1) % b2_hess;
        H_alpha = arma::sum(resp.col(1) % d2elldalpha2_vec);
      }
      grad_beta = trans(x_nb_ext) * w_beta;
      H_beta = trans(x_nb_ext) * (x_nb_ext.each_col() % w_hess_beta);
      H_cross = trans(x_nb_ext) * w_hess_cross;
    }

    dQdtheta_nb = zeros<mat>(n_nb+1,1);
    dQdtheta_nb.submat(0,0,n_nb-1,0) = grad_beta;
    dQdtheta_nb(n_nb,0) = grad_alpha;

    d2Qdtheta2_nb = zeros<mat>(n_nb+1,n_nb+1);
    d2Qdtheta2_nb.submat(0,0,n_nb-1,n_nb-1) = H_beta;
    d2Qdtheta2_nb.submat(n_nb,0,n_nb,n_nb-1) = trans(H_cross);
    d2Qdtheta2_nb.submat(0,n_nb,n_nb-1,n_nb) = H_cross;
    d2Qdtheta2_nb(n_nb,n_nb) = H_alpha;

    change_nb_bfgs = safe_newton_step(d2Qdtheta2_nb, dQdtheta_nb);
    if (change_nb_bfgs.has_nan()) {
      // A permanently singular Hessian: propagate NA into beta_nb_old /
      // alpha_nb_old (so em_step() falls back to the pre-step values) and
      // stop iterating this block -- further steps from NaN parameters are
      // wasted work.
      beta_nb_old = beta_nb_old + change_nb_bfgs.submat(0,0,n_nb-1,0);
      alpha_nb_old = alpha_nb_old + change_nb_bfgs.submat(n_nb,0,n_nb,0).eval()(0,0);
      break;
    }

    maxabschange = max(abs(change_nb_bfgs)).eval()(0,0);
    if(maxabschange>max_upd_par){
      change_nb_bfgs = max_upd_par/maxabschange*change_nb_bfgs;
    }

    beta_nb_old = beta_nb_old + change_nb_bfgs.submat(0,0,n_nb-1,0);
    alpha_nb_old = alpha_nb_old + change_nb_bfgs.submat(n_nb,0,n_nb,0).eval()(0,0);

  }

  double func_val_after_nb = ll_gpd(gamma_z_in,gamma_pl_in,beta_nb_old,alpha_nb_old,beta_pl_in,c_pl,x_mult_z_ext,x_mult_pl_ext,x_nb_ext,x_pl_ext,y,offset_nb,offset_zc,offset_pl_mult,w,family_count,family_zero,has_weights,x_sc_ext,beta_sc_in,offset_sc);

  //Update (beta_pl, beta_sc) jointly (round14 C1)
  // The EV state's expected complete-data log-likelihood
  //   Q_EV = sum_{i: y_i >= c} w_i r_i2 log f(y_i; alpha_i, kappa_i),
  // alpha_i = exp(x_i' beta_pl), kappa_i = c exp(z_i' beta_sc + off_i), has
  // gradient [X' v_s; Z' v_t] and Hessian [[X' D_ss X, X' D_st Z],
  // [Z' D_st X, Z' D_tt Z]], with v and D the per-row derivatives of
  // gpd_derivs_fun() (exact, cross terms included) times w_i r_i2. Newton
  // sub-steps as in the Pareto block, summed into one step for em_step()'s
  // line search, with two changes:
  // * the joint block need not be concave away from its optimum, so the
  //   Newton system uses the negative definite modification of the Hessian
  //   (gpd_newton_step());
  // * a sub-step that would put any observation's kappa_i below
  //   kappa_floor * c, or (round15 0.3) above kappa_ceiling * c, is halved
  //   until none does (kappa_infeasible counts the halvings). The ceiling
  //   keeps the fit off the exponential-tail limit kappa -> Inf; with
  //   kappa_ceiling = Inf it never binds.
  // With fix_scale the scale block is held and beta_pl alone takes the exact
  // Newton step on h_ss (concave), which at beta_sc = 0 is the
  // ev = "pareto" exact M-step.
  int n_sc = x_sc_ext.n_cols;
  arma::vec beta_sc_old = beta_sc_in;
  int kappa_infeasible = 0;
  double log_floor = log(kappa_floor);
  double log_ceiling = log(kappa_ceiling);  // Inf when disabled
  arma::uvec pl_idx = arma::find(y >= c_pl);
  int n_pl_active = pl_idx.n_elem;
  arma::mat x_pl_sub, x_sc_sub;
  arma::vec y_pl_sub, resp2_sub, w_pl_sub, off_sc_sub;
  if (n_pl_active > 0) {
    x_pl_sub = x_pl_ext.rows(pl_idx);
    x_sc_sub = x_sc_ext.rows(pl_idx);
    y_pl_sub = y.elem(pl_idx);
    arma::vec resp2_full = resp.col(2);
    resp2_sub = resp2_full.elem(pl_idx);
    w_pl_sub = w.elem(pl_idx);
    off_sc_sub = offset_sc.elem(pl_idx);
  }
  int n_joint = fix_scale ? n_pl : n_pl + n_sc;

  for (int i_bfgs = 1; i_bfgs <= no_m_bfgs_steps; i_bfgs++) {
    arma::mat g_joint = zeros<mat>(n_joint, 1);
    arma::mat H_joint = zeros<mat>(n_joint, n_joint);

    if (n_pl_active > 0) {
      arma::vec alpha_sub = exp(x_pl_sub * beta_pl_old);
      arma::vec t_sub = x_sc_sub * beta_sc_old + off_sc_sub;   // log(kappa / c)
      arma::vec gs(n_pl_active), gt(n_pl_active), hss(n_pl_active),
                hst(n_pl_active), htt(n_pl_active);
      for (int k = 0; k < n_pl_active; k++) {
        double kappa_k = c_pl * exp(t_sub(k));
        double m_k = y_pl_sub(k) - c_pl;
        gpd_derivs d = gpd_derivs_fun(alpha_sub(k), kappa_k, m_k + kappa_k, m_k);
        gs(k) = d.g_s;
        gt(k) = d.g_t;
        hss(k) = d.h_ss;
        hst(k) = d.h_st;
        htt(k) = d.h_tt;
      }
      arma::vec wr = has_weights ? arma::vec(w_pl_sub % resp2_sub) : resp2_sub;
      g_joint.rows(0, n_pl - 1) = x_pl_sub.t() * (wr % gs);
      H_joint.submat(0, 0, n_pl - 1, n_pl - 1) =
        x_pl_sub.t() * (x_pl_sub.each_col() % (wr % hss));
      if (!fix_scale) {
        g_joint.rows(n_pl, n_joint - 1) = x_sc_sub.t() * (wr % gt);
        arma::mat H_st = x_pl_sub.t() * (x_sc_sub.each_col() % (wr % hst));
        H_joint.submat(0, n_pl, n_pl - 1, n_joint - 1) = H_st;
        H_joint.submat(n_pl, 0, n_joint - 1, n_pl - 1) = H_st.t();
        H_joint.submat(n_pl, n_pl, n_joint - 1, n_joint - 1) =
          x_sc_sub.t() * (x_sc_sub.each_col() % (wr % htt));
      }
    }

    arma::mat step = fix_scale ? safe_newton_step(H_joint, g_joint)
                               : gpd_newton_step(H_joint, g_joint);
    if (step.has_nan()) {
      // As in the Pareto block: NA reaches em_step(), which keeps the old
      // values of this block.
      beta_pl_old = beta_pl_old + step.rows(0, n_pl - 1);
      if (!fix_scale) {
        beta_sc_old = beta_sc_old + step.rows(n_pl, n_joint - 1);
      }
      break;
    }

    maxabschange = arma::abs(step).max();
    if (maxabschange > max_upd_par) {
      step = max_upd_par / maxabschange * step;
    }

    if (!fix_scale) {
      // e_i = log(kappa_i / (kappa_floor c)) >= 0 and
      // h_i = log(kappa_ceiling c / kappa_i) >= 0 at a feasible point.
      arma::vec t0 = x_sc_ext * beta_sc_old + offset_sc;
      arma::vec e0 = t0 - log_floor;
      arma::vec h0 = log_ceiling - t0;
      arma::vec ds = x_sc_ext * arma::vec(step.rows(n_pl, n_joint - 1));
      int halvings = 0;
      while ((arma::any((e0 + ds) < 0) || arma::any((h0 - ds) < 0)) && halvings < 60) {
        step = 0.5 * step;
        ds = 0.5 * ds;
        halvings++;
      }
      if (arma::any((e0 + ds) < 0) || arma::any((h0 - ds) < 0)) {
        step.zeros();
      }
      kappa_infeasible += halvings;
      beta_sc_old = beta_sc_old + step.rows(n_pl, n_joint - 1);
    }
    beta_pl_old = beta_pl_old + step.rows(0, n_pl - 1);
  }

  double func_val_after_pl = ll_gpd(gamma_z_in,gamma_pl_in,beta_nb_in,alpha_nb_in,beta_pl_old,c_pl,x_mult_z_ext,x_mult_pl_ext,x_nb_ext,x_pl_ext,y,offset_nb,offset_zc,offset_pl_mult,w,family_count,family_zero,has_weights,x_sc_ext,beta_sc_old,offset_sc);

  //Update gamma_z with BFGS
  // round8 A.3: X'w / X' diag(w) X instead of a per-row loop building a
  // fresh outer product x_i x_i' (and re-evaluating both linear predictors)
  // every row, every sub-iteration. gamma_pl_old is fixed throughout this
  // block (the gamma_pl block runs after), so its linear predictor is
  // computed once, outside the loop.
  arma::vec eta_pl_mult_fixed = x_mult_pl_ext * gamma_pl_old + offset_pl_mult;
  for(int i_bfgs=1; i_bfgs<=no_m_bfgs_steps; i_bfgs++){
    arma::vec eta_z_i = x_mult_z_ext * gamma_z_old + offset_zc;
    arma::vec denom_vec = 1 + exp(eta_z_i) + exp(eta_pl_mult_fixed);
    // round10 0.5: has_weights guards the multiply, see ll_gpd() above.
    arma::vec z_grad_base = resp.col(0) - exp(eta_z_i)/denom_vec;
    arma::vec w_grad_z = has_weights ? (w % z_grad_base) : z_grad_base;
    dQdgamma_z = x_mult_z_ext.t() * w_grad_z;
    arma::vec z_hess_base = 1.0/denom_vec;
    arma::vec w_hess_z = has_weights ? (w % z_hess_base) : z_hess_base;
    d2Qdgamma2_z = -1.0 * (x_mult_z_ext.t() * (x_mult_z_ext.each_col() % w_hess_z));

    change_mult_z_bfgs = safe_newton_step(d2Qdgamma2_z, dQdgamma_z);
    if (change_mult_z_bfgs.has_nan()) {
      gamma_z_old = gamma_z_old + change_mult_z_bfgs;
      break;
    }

    maxabschange = max(abs(change_mult_z_bfgs)).eval()(0,0);
    if(maxabschange>max_upd_par){
      change_mult_z_bfgs = max_upd_par/maxabschange*change_mult_z_bfgs;
    }
    gamma_z_old = gamma_z_old + change_mult_z_bfgs;

  }

  double func_val_after_mult_z = ll_gpd(gamma_z_old,gamma_pl_in,beta_nb_in,alpha_nb_in,beta_pl_in,c_pl,x_mult_z_ext,x_mult_pl_ext,x_nb_ext,x_pl_ext,y,offset_nb,offset_zc,offset_pl_mult,w,family_count,family_zero,has_weights,x_sc_ext,beta_sc_in,offset_sc);

  //Update gamma_pl with BFGS
  // round8 A.3: same pattern as the gamma_z block; gamma_z_old is now fixed
  // (already updated above), so its linear predictor is computed once.
  arma::vec eta_z_fixed = x_mult_z_ext * gamma_z_old + offset_zc;
  for(int i_bfgs=1; i_bfgs<=no_m_bfgs_steps; i_bfgs++){
    arma::vec eta_pl_mult_i = x_mult_pl_ext * gamma_pl_old + offset_pl_mult;
    arma::vec denom_vec2 = 1 + exp(eta_z_fixed) + exp(eta_pl_mult_i);
    // round10 0.5: has_weights guards the multiply, see ll_gpd() above.
    arma::vec pl_grad_base = resp.col(2) - exp(eta_pl_mult_i)/denom_vec2;
    arma::vec w_grad_pl = has_weights ? (w % pl_grad_base) : pl_grad_base;
    dQdgamma_pl = x_mult_pl_ext.t() * w_grad_pl;
    arma::vec pl_hess_base = 1.0/denom_vec2;
    arma::vec w_hess_pl = has_weights ? (w % pl_hess_base) : pl_hess_base;
    d2Qdgamma2_pl = -1.0 * (x_mult_pl_ext.t() * (x_mult_pl_ext.each_col() % w_hess_pl));

    change_mult_pl_bfgs = safe_newton_step(d2Qdgamma2_pl, dQdgamma_pl);
    if (change_mult_pl_bfgs.has_nan()) {
      gamma_pl_old = gamma_pl_old + change_mult_pl_bfgs;
      break;
    }

    maxabschange = max(abs(change_mult_pl_bfgs)).eval()(0,0);
    if(maxabschange>max_upd_par){
      change_mult_pl_bfgs = max_upd_par/maxabschange*change_mult_pl_bfgs;
    }
    gamma_pl_old = gamma_pl_old + change_mult_pl_bfgs;

  }

  double func_val_after_mult_pl = ll_gpd(gamma_z_in,gamma_pl_old,beta_nb_in,alpha_nb_in,beta_pl_in,c_pl,x_mult_z_ext,x_mult_pl_ext,x_nb_ext,x_pl_ext,y,offset_nb,offset_zc,offset_pl_mult,w,family_count,family_zero,has_weights,x_sc_ext,beta_sc_in,offset_sc);

  // round13j A1: the change_* elements are the step from the OLD point, the
  // sum of each block's no_m_bfgs_steps Newton sub-steps (until 13j, only the
  // last sub-step). em_step() line-searches theta_old + eta * change_*, so
  // eta = 1 is this routine's endpoint and the search runs along the
  // direction actually taken; with the last sub-step alone it could run
  // against it (hks, c.lim = c(50, 200): eta = -1, the interval's edge, on
  // every early step). A NaN sub-step leaves a NaN sum, as before.
  change_nb_bfgs.submat(0,0,n_nb-1,0) = beta_nb_old - beta_nb_in;
  change_nb_bfgs(n_nb,0) = alpha_nb_old - alpha_nb_in;
  change_pl_bfgs = beta_pl_old - beta_pl_in;
  arma::vec change_sc_bfgs = beta_sc_old - beta_sc_in;
  change_mult_z_bfgs = gamma_z_old - gamma_z_in;
  change_mult_pl_bfgs = gamma_pl_old - gamma_pl_in;

  return Rcpp::List::create(
    Rcpp::Named("props") = props,
    Rcpp::Named("resp") = resp,
    Rcpp::Named("beta_nb_old") = beta_nb_old,
    Rcpp::Named("alpha_nb_old") = alpha_nb_old,
    Rcpp::Named("beta_pl_old") = beta_pl_old,
    Rcpp::Named("beta_sc_old") = beta_sc_old,
    Rcpp::Named("change_sc_bfgs") = change_sc_bfgs,
    Rcpp::Named("kappa_infeasible") = kappa_infeasible,
    Rcpp::Named("gamma_z_old") = gamma_z_old,
    Rcpp::Named("gamma_pl_old") = gamma_pl_old,
    Rcpp::Named("change_nb_bfgs") = change_nb_bfgs,
    Rcpp::Named("change_pl_bfgs") = change_pl_bfgs,
    Rcpp::Named("change_mult_z_bfgs") = change_mult_z_bfgs,
    Rcpp::Named("change_mult_pl_bfgs") = change_mult_pl_bfgs,
    Rcpp::Named("func_val_before_bfgs") = func_val_before_bfgs,
    Rcpp::Named("func_val_after_nb") = func_val_after_nb,
    Rcpp::Named("func_val_after_pl") = func_val_after_pl,
    Rcpp::Named("func_val_after_mult_z") = func_val_after_mult_z,
    Rcpp::Named("func_val_after_mult_pl") = func_val_after_mult_pl
  ) ;

}

