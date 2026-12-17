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

// ---- The count-state and multinomial M-step blocks (round15 0.5) -----------
//
// Shared by update_bfgs_fun() (evinf.cpp, ev = "pareto") and
// update_bfgs_gpd() (gpd.cpp, ev = "gpd"), which until round 15 held two
// verbatim copies (the second generated from the first). Moved here
// verbatim: code motion only, so an ev = "pareto" fit runs the same
// floating-point operations as before (the round 15 identity gate). Each
// takes the block's parameters (updated in place) and the M-step's
// Newton-system scratch matrices, as the enclosing function declared them.

inline void evinf_mstep_count_block(arma::vec &beta_nb_old, double &alpha_nb_old,
                                    arma::mat &d2Qdtheta2_nb, arma::mat &dQdtheta_nb,
                                    arma::mat &change_nb_bfgs, double &maxabschange,
                                    const arma::mat &x_nb_ext, const arma::vec &offset_nb,
                                    const arma::vec &y, const arma::mat &resp,
                                    const arma::vec &w, bool has_weights, int family_count,
                                    int family_zero, int no_m_bfgs_steps, double max_upd_par,
                                    int n, int n_nb) {
  using namespace arma;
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
      // round10 0.5: has_weights guards the multiply, see log_lik_fun() in evinf.cpp.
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
      // round10 0.5: has_weights guards the multiply, see log_lik_fun() in evinf.cpp.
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
}

inline void evinf_mstep_mult_z_block(arma::vec &gamma_z_old, arma::mat &dQdgamma_z,
                                     arma::mat &d2Qdgamma2_z, arma::mat &change_mult_z_bfgs,
                                     double &maxabschange, const arma::mat &x_mult_z_ext,
                                     const arma::mat &x_mult_pl_ext, const arma::vec &gamma_pl_old,
                                     const arma::vec &offset_zc, const arma::vec &offset_pl_mult,
                                     const arma::mat &resp, const arma::vec &w, bool has_weights,
                                     int no_m_bfgs_steps, double max_upd_par) {
  using namespace arma;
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
    // round10 0.5: has_weights guards the multiply, see log_lik_fun() in evinf.cpp.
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
}

inline void evinf_mstep_mult_pl_block(arma::vec &gamma_pl_old, arma::mat &dQdgamma_pl,
                                      arma::mat &d2Qdgamma2_pl, arma::mat &change_mult_pl_bfgs,
                                      double &maxabschange, const arma::mat &x_mult_z_ext,
                                      const arma::mat &x_mult_pl_ext, const arma::vec &gamma_z_old,
                                      const arma::vec &offset_zc, const arma::vec &offset_pl_mult,
                                      const arma::mat &resp, const arma::vec &w, bool has_weights,
                                      int no_m_bfgs_steps, double max_upd_par) {
  using namespace arma;
  //Update gamma_pl with BFGS
  // round8 A.3: same pattern as the gamma_z block; gamma_z_old is now fixed
  // (already updated above), so its linear predictor is computed once.
  arma::vec eta_z_fixed = x_mult_z_ext * gamma_z_old + offset_zc;
  for(int i_bfgs=1; i_bfgs<=no_m_bfgs_steps; i_bfgs++){
    arma::vec eta_pl_mult_i = x_mult_pl_ext * gamma_pl_old + offset_pl_mult;
    arma::vec denom_vec2 = 1 + exp(eta_z_fixed) + exp(eta_pl_mult_i);
    // round10 0.5: has_weights guards the multiply, see log_lik_fun() in evinf.cpp.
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
}

#endif
