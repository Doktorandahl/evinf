# Estimation internals: one generalised EM step at a fixed threshold.
# See R/em_fit.R for the map of how the em_*.R files fit together.

# round10 0.7 (review §6): shrink the NB line search's eta interval so it
# never probes a negative alpha_nb. On near-Poisson data (alpha_nb already
# close to 0), the unconstrained eta.int let the Newton step's direction
# push alpha_new negative for some trial eta; log_lik_fun()'s NB branch is
# undefined there (returns NaN/Inf), so stats::optimise() silently
# substituted its own "maximum positive value" and warned on every probe --
# a stream of warnings on affected fits, not a correctness issue in the
# accepted step itself (which never lands outside eta.int).
#
# alpha_new(eta) = alpha_old + eta * d is linear in eta (d is the Newton
# step's alpha component), so the zero-crossing eta_boundary = -alpha_old/d
# is the one point that matters: admissible eta is on the same side of 0 as
# eta_boundary. Shrinking that boundary by `margin` toward 0 keeps every eta
# stats::optimise() actually evaluates (interior to the returned interval,
# never the interval's own endpoints) strictly on the positive-alpha side,
# since alpha_new() is monotonic in eta.
evinf_eta_interval_positive_alpha <- function(eta_int, alpha_old, d, margin = 0.01) {
  if (!is.finite(d) || d == 0 || !is.finite(alpha_old)) {
    return(eta_int)
  }
  eta_boundary <- -alpha_old / d
  if (d > 0) {
    c(max(eta_int[1], eta_boundary * (1 - margin)), eta_int[2])
  } else {
    c(eta_int[1], min(eta_int[2], eta_boundary * (1 - margin)))
  }
}

#' One EM step for the EVZINB / EVINB mixture at fixed \eqn{C_{EV}}
#'
#' Performs a single generalised-EM iteration: the C++ routine
#' \code{update_bfgs_fun()} takes a bounded quasi-Newton step in all free
#' parameters, then each component's step is accepted only if a one-dimensional
#' line search over the damping factor \eqn{\eta} does not decrease the
#' log-likelihood (Appendix A1 of Randahl and Vegelius, 2024). The extreme-value
#' threshold \eqn{C_{EV}} is held fixed.
#'
#' @param y Numeric response vector.
#' @param ext Extended design matrices from \code{\link{em_extend_design}}.
#' @param par List of current parameter values: \code{Beta.multinom.ZC},
#'   \code{Beta.multinom.PL}, \code{Beta.NB}, \code{Alpha.NB}, \code{Beta.PL},
#'   \code{C}.
#' @param control An \code{\link{evinf_control}} object (for
#'   \code{max.upd.par.nb}, \code{no.m.bfgs.steps.nb}, \code{eta.int}).
#' @param fixed_zc When \code{TRUE} (the EVINB case) the zero-inflation
#'   multinomial block is not updated and its line search is skipped.
#' @param family An \code{\link{evinf_family}()} object (round9 E.1); the
#'   default reproduces today's NB/mixture model exactly. For
#'   \code{count = "poisson"}, \code{Alpha.NB} never moves (the M-step's
#'   Newton system is block-diagonal with an exactly-zero step in that
#'   coordinate) -- it is simply dropped from \code{par.all} downstream.
#'
#' @return A list with
#'   \describe{
#'     \item{par}{the updated parameter list (same names as the input);}
#'     \item{par_end}{the updated free parameters as a flat numeric vector;}
#'     \item{max_abs_par_diff}{the largest absolute parameter change this step;}
#'     \item{log_lik}{the log-likelihood at the updated parameters;}
#'     \item{eta}{the damping factor each block's line search chose
#'       (\code{nb}, \code{pl}, \code{zc}, \code{plm}; \code{NA} when the
#'       block was not searched);}
#'     \item{upd_obj}{the raw return of \code{update_bfgs_fun()} (its
#'       \code{prop} and \code{resp} elements are the E-step quantities).}
#'   }
#'
#' @seealso \code{\link{em_fit_fixed_c}}, \code{\link{evzinb}()}, \code{\link{evinb}()}
#' @keywords internal
em_step <- function(y, ext, par, control, fixed_zc = FALSE, family = evinf_family()) {
  n_beta_nb <- ncol(ext$nb)
  family_count_code <- evinf_family_count_code(family)
  family_zero_code <- evinf_family_zero_code(family)
  # round14 B3 / C1: an ev = "gpd" fit's likelihood reads its scale block,
  # which the M-step moves jointly with Beta.PL; ev = "pareto" passes NULLs
  # the C++ never reads. control$fix_scale (internal, undocumented) holds the
  # scale block at its start: the nesting check of round14 C.
  family_ev_code <- evinf_family_ev_code(family)
  gpd <- family_ev_code == 1L
  sc_old <- par$Beta.Scale
  fix_scale <- isTRUE(control$fix_scale)

  zc_old      <- par$Beta.multinom.ZC
  pl_mult_old <- par$Beta.multinom.PL
  nb_old      <- par$Beta.NB
  alpha_old   <- par$Alpha.NB
  pl_old      <- par$Beta.PL
  c_pl        <- par$C

  par_start <- c(zc_old, pl_mult_old, nb_old, abs(alpha_old), pl_old, sc_old)

  ll <- function(zc, plm, nb, al, pl, sc = sc_old) {
    log_lik_fun(zc, plm, nb, al, pl, c_pl,
                ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
                ext$offset_zc, ext$offset_pl_mult, ext$weights, family_count_code,
                family_zero_code, ext$has_weights, family_ev_code, ext$sc,
                sc, ext$offset_sc)
  }

  # audit0.10 §1.8: pdf.pl.type = "exact" uses the discretised-Pareto
  # derivatives in the M-step instead of the continuous-Pareto approximation;
  # the likelihood itself (ll() above) is always the discretised pmf either way.
  upd <- update_bfgs_fun(
    zc_old, pl_mult_old, nb_old, alpha_old, pl_old, c_pl,
    ext$zc, ext$pl_mult, ext$nb, ext$pl, y,
    control$max.upd.par.nb, control$no.m.bfgs.steps.nb, ext$offset,
    ext$offset_zc, ext$offset_pl_mult, ext$weights,
    family_count_code, identical(control$pdf.pl.type, "exact"), family_zero_code,
    ext$has_weights, family_ev_code, ext$sc, sc_old, ext$offset_sc,
    control$kappa_floor %||% 0.1, fix_scale, control$kappa_ceiling %||% 1e3
  )

  # --- take the BFGS values where they are finite, otherwise keep the old ----
  nb_new      <- if (sum(is.na(upd$beta_nb_old))  == 0) upd$beta_nb_old  else nb_old
  alpha_new   <- if (sum(is.na(upd$alpha_nb_old)) == 0) upd$alpha_nb_old else alpha_old
  pl_new      <- if (sum(is.na(upd$beta_pl_old))  == 0) upd$beta_pl_old  else pl_old
  # round14 C1: the scale block moves with Beta.PL, or not at all.
  sc_new <- sc_old
  if (gpd) {
    if (anyNA(upd$beta_pl_old) || anyNA(upd$beta_sc_old)) {
      pl_new <- pl_old
    } else {
      sc_new <- upd$beta_sc_old
    }
  }
  pl_mult_new <- if (sum(is.na(upd$gamma_pl_old)) == 0) upd$gamma_pl_old else pl_mult_old
  zc_new <- if (fixed_zc) {
    zc_old
  } else if (sum(is.na(upd$gamma_z_old)) == 0) {
    upd$gamma_z_old
  } else {
    zc_old
  }

  # --- line search over eta for each component that stepped downhill ---------
  # round13j A1: the eta each block's line search chose (NA: not searched).
  eta <- c(nb = NA_real_, pl = NA_real_, zc = NA_real_, plm = NA_real_)
  if (!is.na(upd$func_val_after_nb) &&
      upd$func_val_after_nb < upd$func_val_before_bfgs &&
      sum(is.na(upd$change_nb_bfgs)) == 0) {
    theta0 <- c(nb_old, alpha_old)
    obj_nb <- function(eta) {
      th <- theta0 + eta * upd$change_nb_bfgs
      -1.0 * ll(zc_old, pl_mult_old, th[seq_len(n_beta_nb)],
                th[n_beta_nb + 1], pl_old)
    }
    eta_int_nb <- evinf_eta_interval_positive_alpha(
      control$eta.int, alpha_old, upd$change_nb_bfgs[n_beta_nb + 1]
    )
    opt_nb <- stats::optimise(obj_nb, interval = eta_int_nb)
    th <- theta0 + opt_nb$minimum * upd$change_nb_bfgs
    eta[["nb"]] <- opt_nb$minimum
    # round13i C2: when the guard shortened eta.int, the dispersion's bound
    # also holds back the NB coefficients, which share the step: near
    # alpha_nb = 0 the whole NB block stopped moving and the EM declared
    # convergence on a stalled fit (hks, c.lim = c(50, 200), init.C = 98:
    # log-likelihood -17315 against -6108). Search the coefficients' part of
    # the step too, the dispersion held, over the full eta.int, and keep the
    # better. Fits on which the guard never binds are unchanged.
    if (!identical(eta_int_nb, control$eta.int)) {
      dir_beta <- upd$change_nb_bfgs
      dir_beta[n_beta_nb + 1] <- 0
      obj_beta <- function(eta) {
        thb <- theta0 + eta * dir_beta
        -1.0 * ll(zc_old, pl_mult_old, thb[seq_len(n_beta_nb)],
                  thb[n_beta_nb + 1], pl_old)
      }
      opt_beta <- stats::optimise(obj_beta, interval = control$eta.int)
      if (isTRUE(opt_beta$objective < opt_nb$objective)) {
        th <- theta0 + opt_beta$minimum * dir_beta
        eta[["nb"]] <- opt_beta$minimum
      }
    }
    nb_new    <- th[seq_len(n_beta_nb)]
    alpha_new <- th[n_beta_nb + 1]
  }

  if (!is.na(upd$func_val_after_pl) &&
      upd$func_val_after_pl < upd$func_val_before_bfgs) {
    if (gpd && !fix_scale) {
      # round14 C1: along the joint (Beta.PL, Beta.Scale) step, over the
      # part of eta.int that keeps every kappa_i >= kappa_floor * C_EV and
      # (round15 0.3) <= kappa_ceiling * C_EV (the C++ sub-steps were
      # already held there, so eta = 1 is feasible).
      d_sc <- as.numeric(upd$change_sc_bfgs)
      eta_int_pl <- evinf_kappa_eta_interval(
        control$eta.int, ext, sc_old, d_sc, control$kappa_floor %||% 0.1,
        control$kappa_ceiling %||% 1e3, rows = evinf_kappa_rows(y, c_pl)
      )
      if (!anyNA(d_sc) && eta_int_pl[2] > eta_int_pl[1]) {
        obj_pl <- function(eta) {
          -1.0 * ll(zc_old, pl_mult_old, nb_old, alpha_old,
                    pl_old + eta * upd$change_pl_bfgs, sc_old + eta * d_sc)
        }
        eta_pl <- stats::optimise(obj_pl, interval = eta_int_pl)$minimum
        pl_new <- pl_old + eta_pl * upd$change_pl_bfgs
        sc_new <- sc_old + eta_pl * d_sc
        eta[["pl"]] <- eta_pl
      }
    } else {
      obj_pl <- function(eta) {
        -1.0 * ll(zc_old, pl_mult_old, nb_old, alpha_old,
                  pl_old + eta * upd$change_pl_bfgs)
      }
      eta_pl <- stats::optimise(obj_pl, interval = control$eta.int)$minimum
      pl_new <- pl_old + eta_pl * upd$change_pl_bfgs
      eta[["pl"]] <- eta_pl
    }
  }

  if (!fixed_zc &&
      !is.na(upd$func_val_after_mult_z) &&
      upd$func_val_after_mult_z < upd$func_val_before_bfgs) {
    obj_zc <- function(eta) {
      -1.0 * ll(zc_old + eta * upd$change_mult_z_bfgs, pl_mult_old,
                nb_old, alpha_old, pl_old)
    }
    eta_zc <- stats::optimise(obj_zc, interval = control$eta.int)$minimum
    zc_new <- zc_old + eta_zc * upd$change_mult_z_bfgs
    eta[["zc"]] <- eta_zc
  }

  if (!is.na(upd$func_val_after_mult_pl) &&
      upd$func_val_after_mult_pl < upd$func_val_before_bfgs) {
    obj_plm <- function(eta) {
      -1.0 * ll(zc_old, pl_mult_old + eta * upd$change_mult_pl_bfgs,
                nb_old, alpha_old, pl_old)
    }
    eta_plm <- stats::optimise(obj_plm, interval = control$eta.int)$minimum
    pl_mult_new <- pl_mult_old + eta_plm * upd$change_mult_pl_bfgs
    eta[["plm"]] <- eta_plm
  }

  # round13i C2: each block's step is searched with the other blocks at their
  # old values, so the four steps together can lower the log-likelihood
  # (seen on hks with a narrow c.lim; never on the default fits of
  # sim_evzinb, genevzinb2 or hks). Such a step is not taken: the step keeps
  # the single block's update that does best, or no update.
  ll_new <- ll(zc_new, pl_mult_new, nb_new, alpha_new, pl_new, sc_new)
  if (evinf_step_lowers(upd$func_val_before_bfgs, ll_new)) {
    # round14 C1: the scale block travels with Beta.PL (sc_old = NULL, and
    # these lists unchanged in effect, for ev = "pareto").
    cands <- list(
      list(zc_old, pl_mult_old, nb_new, alpha_new, pl_old, sc_old),
      list(zc_old, pl_mult_old, nb_old, alpha_old, pl_new, sc_new),
      list(zc_new, pl_mult_old, nb_old, alpha_old, pl_old, sc_old),
      list(zc_old, pl_mult_new, nb_old, alpha_old, pl_old, sc_old),
      list(zc_old, pl_mult_old, nb_old, alpha_old, pl_old, sc_old)
    )
    lls <- vapply(cands, function(p) ll(p[[1]], p[[2]], p[[3]], p[[4]], p[[5]], p[[6]]),
                  numeric(1))
    lls[!is.finite(lls)] <- -Inf
    best <- which.max(lls)
    p <- cands[[best]]
    zc_new <- p[[1]]; pl_mult_new <- p[[2]]; nb_new <- p[[3]]
    alpha_new <- p[[4]]; pl_new <- p[[5]]; sc_new <- p[[6]]
    ll_new <- if (is.finite(lls[best])) lls[best] else upd$func_val_before_bfgs
  }

  par_end <- c(zc_new, pl_mult_new, nb_new, alpha_new, pl_new, sc_new)

  par_new <- list(
    Beta.multinom.ZC = zc_new,
    Beta.multinom.PL = pl_mult_new,
    Beta.NB          = nb_new,
    Alpha.NB         = alpha_new,
    Beta.PL          = pl_new,
    C                = c_pl
  )
  # round14 A3 / C1: the scale block of an ev = "gpd" fit (absent, not
  # NULL, for ev = "pareto").
  par_new$Beta.Scale <- sc_new

  list(
    par = par_new,
    par_end          = par_end,
    max_abs_par_diff = max(abs(par_end - par_start)),
    delta_par        = par_end - par_start,
    log_lik          = ll_new,
    upd_obj          = upd,
    eta              = eta
  )
}

# round13i C2: does a step from log-likelihood `before` to `after` lower it,
# beyond rounding? A non-finite `after` from a finite `before` does.
evinf_step_lowers <- function(before, after) {
  is.finite(before) &&
    !(is.finite(after) && after >= before - 1e-8 * max(1, abs(before)))
}

# round14 C1: the part of `eta_int` over which the scale step
# sc0 + eta * d_sc keeps every observation's kappa_i = C exp(z_i' sc + off_i)
# at or above kappa_floor * C and (round15 0.3) at or below
# kappa_ceiling * C. With t_i = z_i' sc0 + off_i, e_i = t_i - log(kappa_floor)
# and h_i = log(kappa_ceiling) - t_i (both >= 0 at the feasible start) and
# s_i = z_i' d_sc, row i needs e_i + eta s_i >= 0 and h_i - eta s_i >= 0.
# Always contains 0. kappa_ceiling = Inf gives h_i = Inf, which never binds.
# round15b A1: only the rows `rows` (logical, NULL for all) are bounded: those
# with y >= C_EV, the rows with EV-state likelihood (evinf_kappa_rows()).
evinf_kappa_eta_interval <- function(eta_int, ext, sc0, d_sc, kappa_floor,
                                     kappa_ceiling = Inf, rows = NULL) {
  if (anyNA(d_sc)) {
    return(c(0, 0))
  }
  t0 <- drop(ext$sc %*% sc0) + ext$offset_sc
  s <- drop(ext$sc %*% d_sc)
  if (!is.null(rows)) {
    t0 <- t0[rows]
    s <- s[rows]
  }
  e <- pmax(t0 - log(kappa_floor), 0)
  h <- pmax(log(kappa_ceiling) - t0, 0)
  neg <- s < 0
  pos <- s > 0
  # the floor: s_i < 0 bounds eta above, s_i > 0 below; the ceiling the
  # other way round.
  hi <- min(Inf, e[neg] / -s[neg], h[pos] / s[pos])
  lo <- max(-Inf, -e[pos] / s[pos], -h[neg] / -s[neg])
  c(max(eta_int[1], lo), min(eta_int[2], hi))
}
