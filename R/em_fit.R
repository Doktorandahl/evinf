# Estimation internals: the EM / ECME driver for evzinb() and evinb().
#
# How the R/em_*.R files fit together:
#
#   em_fit()                          <- the driver (this file)
#     em_c_candidates()  ............ R/em_candidates.R  (the C_EV search grid)
#     loop over two phases (warm-up, convergence):
#       em_fit_fixed_c()  .......... R/em_fixed_c.R      (EM iterations at fixed C_EV)
#         em_step()  ............... R/em_step.R         (one EM iteration)
#           em_extend_design()  ... R/em_candidates.R    (add the intercept column)
#       em_profile_c()  ............ R/em_profile_c.R    (ECME update of C_EV)
#     em_fitted_values()  ......... R/em_fitted.R        (fitted quantities)
#
# run_evzinb() / run_evinb() (R/evzinb.R, R/evinb.R) call em_fit() and reshape
# its return list into the fitted model object; bootrun_*() do the same on a
# resample. The list element names below are read by those callers, by
# summary()/glance()/c_profile() and by the test suite, so they must not change.

#' EM / ECME driver for the EVZINB and EVINB models
#'
#' Estimates an EVZINB or EVINB model by the generalised-EM / ECME algorithm of
#' Appendix A1 in Randahl and Vegelius (2024). It alternates between EM
#' iterations at a fixed extreme-value threshold (\code{\link{em_fit_fixed_c}})
#' and a grid update of that threshold (\code{\link{em_profile_c}}), first in a
#' short "warm-up" phase (\code{control$max.no.em.steps.warmup} EM steps) and
#' then in a "convergence" phase that runs to \code{control$max.diff.par}.
#'
#' @param y Numeric response vector.
#' @param x.obj List of raw component design matrices (elements
#'   \code{X.multinom.ZC}, \code{X.multinom.PL}, \code{X.NB}, \code{X.PL}, each a
#'   numeric matrix \eqn{n \times p} without an intercept column or \code{NULL};
#'   optional \code{offset.nb}).
#' @param ini.val List of starting values (\code{Beta.multinom.ZC},
#'   \code{Beta.multinom.PL}, \code{Beta.NB}, \code{Alpha.NB}, \code{Beta.PL},
#'   \code{C}).
#' @param control An \code{\link{evinf_control}} object.
#' @param model \code{"evzinb"} (all three latent states free) or \code{"evinb"}
#'   (the zero-inflation component is switched off: its coefficients are held at
#'   \code{ini.val$Beta.multinom.ZC} in the convergence phase and in every
#'   \eqn{C_{EV}} profile).
#' @param full_sample \code{TRUE} for the full-sample fit, \code{FALSE} for a
#'   bootstrap replicate. Controls only whether a \code{max.c.iter} cap-out emits
#'   a \code{warning()} (bootstrap replicates already record it via
#'   \code{converge} / \code{c_converged} without one).
#' @param family An \code{\link{evinf_family}()} object (round9 E.1); the
#'   default reproduces today's NB/mixture model exactly. For
#'   \code{count = "poisson"}, \code{Alpha.NB} is dropped from \code{par.all}.
#'
#' @return A list with, among others, \code{par.mat} (estimated parameters),
#'   \code{log.lik}, \code{AIC}, \code{BIC}, \code{resp} (posterior state
#'   probabilities), \code{converge}, \code{c_converged} (did the
#'   convergence-phase C_EV profile settle within \code{max.c.iter}),
#'   \code{c_warmup_capped} (the same, for the warm-up phase), \code{c_profile},
#'   \code{c_trace}, \code{log.lik.vec.all}, \code{loglik_recomputed}, the
#'   fitted-value vectors (\code{mu.nb.vec}, \code{alpha.pl.vec},
#'   \code{y.hat.pl*}, ...) and the design matrices. The exact set and names
#'   are consumed by \code{run_evzinb()} / \code{run_evinb()}.
#'
#' @details For \code{model = "evinb"} the zero-inflation multinomial block is
#'   held at its initial value (\code{ini.val$Beta.multinom.ZC}) throughout both
#'   phases and in every \eqn{C_{EV}} profile.
#'
#' @seealso \code{\link{evzinb}()}, \code{\link{evinb}()}
#' @keywords internal
em_fit <- function(y, x.obj, ini.val, control,
                   model = c("evzinb", "evinb"), full_sample = TRUE,
                   family = evinf_family()) {
  model <- match.arg(model)
  ext <- em_extend_design(x.obj, length(y))
  # round9 D.2 (audit §5.6): BIC's `n` is sum(weights) -- the row count when
  # weights = 1 (the default), the effective sample size for frequency
  # weights otherwise.
  n <- sum(ext$weights)

  max_c_iter <- control$max.c.iter %||% 50
  c.range <- em_c_candidates(y, control$c.lim, control$prune.c.range)

  control.warmup <- control
  control.warmup$max.no.em.steps <- control$max.no.em.steps.warmup

  prel.val <- ini.val
  log.lik.vec.all <- NULL
  c_trace <- numeric(0)
  log.lik.vec <- NULL
  est.obj <- NULL

  fixed_zc <- model == "evinb"
  # round15 0.2 (D14): does the C_EV update weigh both scale conventions?
  shift_on <- evinf_scale_shift_on(family, control)
  # round15b A1: is the scale free and bounded on the rows with y >= C_EV?
  # Then a C_EV update also keeps those rows feasible (evinf_c_update_both()).
  bounded <- evinf_is_gpd(family) && !isTRUE(control$fix_scale)
  # round13f C1: when the log-likelihood is non-finite at every candidate
  # (e.g. the NB dispersion stepped below zero on data with no extreme tail),
  # the C_EV update keeps the current C_EV instead of stopping; this records
  # whether the last update did.
  c_profile_nonfinite <- FALSE

  # --- warm-up phase -------------------------------------------------------
  cat("Begin warm-up", "\n", sep = "")
  c.abs.diff <- 100
  n.c.iter.warmup <- 0L
  while (c.abs.diff > 0 && n.c.iter.warmup < max_c_iter) {
    n.c.iter.warmup <- n.c.iter.warmup + 1L
    est.obj <- em_fit_fixed_c(y, x.obj, prel.val, control.warmup,
                              fixed_zc = fixed_zc, family = family)
    log.lik.vec.all <- c(log.lik.vec.all, est.obj$log.lik.vec)
    prel.val <- est.obj$par.mat

    prof <- em_profile_c(y, x.obj, prel.val, c.range, family = family,
                         keep_c = prel.val$C)
    log.lik.vec <- prof$profile$loglik
    c.pl.new <- prof$c_hat
    c_profile_nonfinite <- isTRUE(prof$nonfinite)
    # round15 0.2: an ev = "gpd" fit moves C_EV under the better of the two
    # scale conventions (evinf_c_update_both()). round15b A1: at a feasible
    # start for the new C_EV's bounded rows.
    if (bounded && !c_profile_nonfinite) {
      upd_c <- evinf_c_update_both(prof, y, x.obj, prel.val, c.range, family, control,
                                   absolute = shift_on)
      log.lik.vec <- upd_c$loglik
      c.pl.new <- upd_c$c_hat
      prel.val$Beta.Scale <- upd_c$par$Beta.Scale
    }
    c_trace <- c(c_trace, c.pl.new)

    c.abs.diff <- abs(c.pl.new - prel.val$C)
    prel.val$C <- c.pl.new
    func.val <- max(log.lik.vec)
    if (!c_profile_nonfinite) {
      log.lik.vec.all <- c(log.lik.vec.all, func.val)
    }
    cat("The new c is ", c.pl.new, ". The function value is ",
        round(func.val, 4), "\n", sep = "")
    prel.val$C <- c.pl.new
  }

  # round8 0.6 (review §7): the warm-up phase can hit max.c.iter exactly like
  # the convergence phase does (audit0.10 §1.4), but until now nothing
  # recorded it -- c_converged below only covers the convergence-phase loop.
  # Capture the warm-up exit condition before c.abs.diff is reset for the
  # convergence phase.
  c_warmup_capped <- c.abs.diff > 0 && n.c.iter.warmup >= max_c_iter
  # round10 G.2 (audit §5.10): the warm-up/convergence boundary in c_trace
  # (one entry per outer C_EV iteration) and in log.lik.vec.all (inner EM
  # steps interleaved with per-iteration summaries) -- captured here, before
  # the convergence phase below extends both vectors, so plot(type =
  # "trace") can mark where warm-up ends.
  n_c_iter_warmup <- n.c.iter.warmup
  n_loglik_warmup <- length(log.lik.vec.all)
  if (c_warmup_capped && full_sample) {
    warning(
      "em_fit(): the warm-up C_EV profile did not settle within ",
      "max.c.iter = ", max_c_iter, " iterations. Warm-up is a short ",
      "exploratory phase, so this alone is not necessarily a problem, but ",
      "if the convergence phase below also fails to settle, consider ",
      "raising max.c.iter.",
      call. = FALSE
    )
  }

  # --- convergence phase --------------------------------------------------
  cat("End warm-up. Run until convergence", "\n", sep = "")
  c.abs.diff <- 100
  n.c.iter.conv <- 0L
  while (c.abs.diff > 0 && n.c.iter.conv < max_c_iter && !c_profile_nonfinite) {
    n.c.iter.conv <- n.c.iter.conv + 1L
    est.obj <- em_fit_fixed_c(y, x.obj, prel.val, control, fixed_zc = fixed_zc,
                              family = family)
    log.lik.vec.all <- c(log.lik.vec.all, est.obj$log.lik.vec)
    prel.val <- est.obj$par.mat

    prof <- em_profile_c(y, x.obj, prel.val, c.range, family = family,
                         keep_c = prel.val$C)
    log.lik.vec <- prof$profile$loglik
    c.pl.new <- prof$c_hat
    c_profile_nonfinite <- isTRUE(prof$nonfinite)
    if (bounded && !c_profile_nonfinite) {
      upd_c <- evinf_c_update_both(prof, y, x.obj, prel.val, c.range, family, control,
                                   absolute = shift_on)
      log.lik.vec <- upd_c$loglik
      c.pl.new <- upd_c$c_hat
      prel.val$Beta.Scale <- upd_c$par$Beta.Scale
    }
    c_trace <- c(c_trace, c.pl.new)

    c.abs.diff <- abs(c.pl.new - prel.val$C)
    prel.val$C <- c.pl.new
    func.val <- max(log.lik.vec.all)
    log.lik.vec.all <- c(log.lik.vec.all, func.val)
    cat("The new c is ", c.pl.new, ". The function value is ",
        round(func.val, 4), "\n", sep = "")
    prel.val$C <- c.pl.new
  }

  # audit0.10 §1.4: the C_EV profile can oscillate between candidate values
  # forever (a discrete grid + an inner EM that stops at max.diff.par). If the
  # cap was hit without settling, flag it distinctly from est.obj$converge (the
  # inner EM's own convergence) via c_converged, and fold it into converge so
  # existing consumers of that field still see a failed fit.
  c_converged <- !(c.abs.diff > 0 && n.c.iter.conv >= max_c_iter)
  if (!c_converged) {
    last_two <- utils::tail(c_trace, 2)
    if (full_sample) {
      warning(
        "em_fit(): the C_EV profile did not settle within max.c.iter = ",
        max_c_iter, " iterations (last two values: ",
        paste(round(last_two, 4), collapse = ", "), "). Consider raising ",
        "max.c.iter, or check $c_trace for oscillation.",
        call. = FALSE
      )
    }
  }

  # round13f C1: a C_EV profile that was non-finite at every candidate ends
  # the ascent. The EM has then left the region where the likelihood is
  # defined (on data with no extreme tail, the NB dispersion can step below
  # zero in the warm-up) and does not come back, so the fit keeps its
  # starting values and is flagged degenerate, as the profile search falls
  # back to its starting values when this warm start fails.
  if (c_profile_nonfinite) {
    prel.val <- ini.val
    c.pl.new <- ini.val$C
    est.obj$converge <- FALSE
    if (full_sample) {
      warning(
        "em_fit(): the log-likelihood is NaN or infinite at every C_EV ",
        "candidate in c.lim, so the fit keeps its starting values and is ",
        "flagged degenerate ($degenerate_reason). Try a different c.lim, or ",
        "c_search = \"profile\".",
        call. = FALSE
      )
    }
  }

  final.val <- prel.val

  # round13i C2: a fit that stopped on max.no.em.steps, or ended below the
  # log-likelihood of its own starting values, is not returned as if fine.
  # On hks with a narrow c.lim (c(80, 120)) the ascent from the default
  # starting values climbs a ridge (count_troopLag near 6, against 0.01 at
  # the maximum) at the step cap and stops on the iteration cap at a
  # log-likelihood near -17900, against -6108 at the profile's maximum in
  # that range, with nothing but $converge = FALSE to say so. Bootstrap
  # replicates already count a capped fit as degenerate
  # (evinf_flag_degenerate()); the full-sample fit now says so too.
  stop_reason <- NULL
  ll_below_start <- FALSE
  if (!c_profile_nonfinite) {
    ll_start <- evinf_loglik_at(y, x.obj, ini.val, family)
    ll_end <- evinf_loglik_at(y, x.obj, final.val, family)
    ll_below_start <- evinf_step_lowers(ll_start, ll_end)
    if (ll_below_start) {
      stop_reason <- sprintf(
        "log-likelihood %.2f at the end is below %.2f at the starting values",
        ll_end, ll_start)
    } else if (!isTRUE(est.obj$converge)) {
      # round14 0.3: with why, when the last scaled check could say.
      stop_reason <- if (!is.null(est.obj$cap_reason)) {
        sprintf("%s; at C_EV = %g", est.obj$cap_reason, prel.val$C)
      } else {
        sprintf("EM did not converge within max.no.em.steps (%d) at C_EV = %g",
                as.integer(control$max.no.em.steps), prel.val$C)
      }
    }
    if (!is.null(stop_reason) && full_sample) {
      warning(
        "em_fit(): ", stop_reason, ", so the fit is flagged degenerate ",
        "($degenerate_reason). From the default starting values the ",
        "C_EV ascent can stall far from the maximum when c.lim is narrow: ",
        "try c_search = \"profile\" (the default), a wider c.lim, or a ",
        "larger max.no.em.steps.",
        call. = FALSE
      )
    }
  }

  # par.mat$Props / resp came from step$upd_obj at the START of the last EM
  # step (em_fit_fixed_c()), i.e. one step behind the returned parameters
  # (par <- step$par happens after upd_obj is computed). Recompute both at
  # the actual returned parameters and the final C_EV -- this is what
  # object$props / object$resp (and the fitted$prob_* / posterior_* vectors
  # derived from them) end up as -- using the same stable softmax as the
  # C++ E-step (fill_props_row()) and the R-side E-step responsibilities
  # formula.
  final.val$Props <- evinf_stable_props3(
    as.numeric(ext$zc %*% final.val$Beta.multinom.ZC) + ext$offset_zc,
    as.numeric(ext$pl_mult %*% final.val$Beta.multinom.PL) + ext$offset_pl_mult
  )

  # round8 0.3 (review §4): em_fitted_values() used to run on props.old (the
  # one-step-stale E-step prior), so object$fitted$y.hat.pl_* disagreed with
  # object$fitted$prob_* / predict(type = "harmonic") -- both should reflect
  # the same, final-parameter props. final.val$Props above doesn't depend on
  # fv, so this is a reorder, not a second pass: compute it first and feed it
  # into em_fitted_values() instead of props.old.
  fv <- em_fitted_values(x.obj, final.val, final.val$Props, c.pl.new,
                        model = model, floor = control$alpha_pl_floor %||% 0.01)

  # round15 E1: the R E-step has a GPD branch (equal to the C++ E-step,
  # evinf_gpd_responsibilities(), to 1e-12), so both EV states share it.
  final.resp <- evinf_responsibilities(
    y, fv$mu.nb.vec, final.val$Alpha.NB, fv$alpha.pl.vec, c.pl.new, final.val$Props,
    family = family,
    kappa = if (evinf_is_gpd(family)) c.pl.new * evinf_kappa_ratio(ext, final.val$Beta.Scale)
  )
  # The C++ E-step a gpd fit used before round15 E1 returned no row names;
  # keep its $resp so (a Pareto fit's is untouched).
  if (evinf_is_gpd(family)) rownames(final.resp) <- NULL

  # round9 E.1 (audit §5.5): Alpha.NB is not a free parameter for a Poisson
  # count state -- dropped from par.all entirely (not merely fixed), so
  # npar/AIC/BIC/LR degrees of freedom shrink by one and it never appears in
  # coef()/vcov()/confint()/tidy() downstream (evinf_flatten_coef()).
  # round14 A3: an ev = "gpd" fit's scale block follows Beta.PL (and is
  # absent, so c() adds nothing, for ev = "pareto").
  par.all <- if (family$count == "poisson") {
    c(final.val$Beta.multinom.ZC, final.val$Beta.multinom.PL, final.val$Beta.NB,
      final.val$Beta.PL, final.val$Beta.Scale, final.val$C)
  } else {
    c(final.val$Beta.multinom.ZC, final.val$Beta.multinom.PL, final.val$Beta.NB,
      final.val$Alpha.NB, final.val$Beta.PL, final.val$Beta.Scale, final.val$C)
  }
  n.par <- length(par.all)

  # audit 2.13: the trace maximum is not guaranteed to be the log-likelihood at
  # the returned parameters. Recompute there; if they disagree, trust the value
  # at the returned parameters for log.lik / AIC / BIC.
  ll.at.par <- log_lik_fun(
    final.val$Beta.multinom.ZC, final.val$Beta.multinom.PL, final.val$Beta.NB,
    final.val$Alpha.NB, final.val$Beta.PL, final.val$C,
    ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
    ext$offset_zc, ext$offset_pl_mult, ext$weights, evinf_family_count_code(family),
    evinf_family_zero_code(family), ext$has_weights,
    # round14 B3: the scale block of an ev = "gpd" fit (NULL, unread, otherwise).
    evinf_family_ev_code(family), ext$sc, final.val$Beta.Scale, ext$offset_sc
  )
  # round13f C1: also when the trace maximum is NaN (a non-finite step).
  loglik_recomputed <- isTRUE(is.finite(ll.at.par) &&
                                !isTRUE(abs(ll.at.par - func.val) <= 1e-6))
  if (loglik_recomputed) {
    func.val <- ll.at.par
  }

  out <- list(
    control          = control,
    family           = family,
    par.mat          = final.val,
    log.lik.vec.all  = log.lik.vec.all,
    c_profile        = data.frame(c = c.range, loglik = log.lik.vec),
    c_trace          = c_trace,
    log.lik          = func.val,
    resp             = final.resp,
    converge         = est.obj$converge && c_converged,
    c_converged      = c_converged,
    c_warmup_capped  = c_warmup_capped,
    n_c_iter_warmup  = n_c_iter_warmup,
    n_loglik_warmup  = n_loglik_warmup,
    ini.val          = ini.val,
    x.nb             = x.obj$X.NB,
    x.pl             = x.obj$X.PL,
    x.multinom.zc    = x.obj$X.multinom.ZC,
    x.multinom.pl    = x.obj$X.multinom.PL,
    median.pl.vec    = fv$median.pl.vec,
    mean.pl.vec      = fv$mean.pl.vec,
    y                = y,
    y.hat.plmedian   = fv$y.hat.plmedian,
    y.hat.plmean     = fv$y.hat.plmean,
    y.hat.plexpElogy = fv$y.hat.plexpElogy,
    mu.nb.vec        = fv$mu.nb.vec,
    alpha.pl.vec     = fv$alpha.pl.vec,
    exp.E.log.y      = fv$exp.E.log.y,
    y.hat.pl.E.inv.y = fv$y.hat.pl.E.inv.y,
    par.all          = par.all,
    BIC              = log(n) * n.par - 2 * func.val,
    AIC              = 2 * n.par - 2 * func.val,
    loglik_recomputed = loglik_recomputed
  )
  # round14 A2: the scale design of an ev = "gpd" fit (absent otherwise).
  out$x.sc <- x.obj$X.Scale
  # round14 C1: where the fitted scales sit relative to the floor (D6: within
  # 1% of it counts as at the floor), and (round15 0.3) the ceiling.
  # round15b A2: over the rows the bounds bind on (y >= C_EV,
  # evinf_kappa_rows()); *_all over every row, whose kappa_i outside the
  # bounds is a covariate extrapolation, not a fitted value.
  if (evinf_is_gpd(family)) {
    kd <- evinf_kappa_diagnostics(ext, final.val$Beta.Scale, y, final.val$C, control)
    out[names(kd)] <- kd
  }
  # Only on such a fit, so every other fit is unchanged.
  if (c_profile_nonfinite) {
    out$c_profile_nonfinite <- TRUE
    out$degenerate <- TRUE
    out$degenerate_reason <- evinf_nonfinite_reason
  }
  if (!is.null(stop_reason)) {
    if (ll_below_start) {
      out$ll_below_start <- TRUE
    }
    out$degenerate <- TRUE
    out$degenerate_reason <- stop_reason
  }
  out
}

# The degenerate reason of a fit whose C_EV profile was non-finite at every
# candidate (round13f C1).
evinf_nonfinite_reason <-
  "log-likelihood NaN or infinite at every C_EV candidate; starting values kept"

# round14 C1: kappa_i / C_EV = exp(z_i' Beta.Scale + offset_i) for every row.
evinf_kappa_ratio <- function(ext, beta_sc) {
  exp(drop(ext$sc %*% beta_sc) + ext$offset_sc)
}

# round15b A2: a gpd fit's stored scale diagnostics. kappa_ratio_range,
# min/max_kappa_ratio and kappa_at_floor/kappa_at_ceiling (within 1% of the
# bound, D6) describe the rows the bounds bind on, those with y >= C_EV;
# min/max_kappa_ratio_all describe every row. With no row at or above C_EV
# (possible only at a C_EV outside the data), the constrained fields are NA
# and neither bound is hit.
evinf_kappa_diagnostics <- function(ext, beta_sc, y, C, control) {
  kr_all <- evinf_kappa_ratio(ext, beta_sc)
  kr <- kr_all[evinf_kappa_rows(y, C)]
  rng <- if (length(kr)) range(kr) else c(NA_real_, NA_real_)
  list(
    kappa_ratio_range = rng,
    min_kappa_ratio = rng[1],
    max_kappa_ratio = rng[2],
    min_kappa_ratio_all = min(kr_all),
    max_kappa_ratio_all = max(kr_all),
    kappa_at_floor = isTRUE(rng[1] <= (control$kappa_floor %||% 0.1) * 1.01),
    kappa_at_ceiling = isTRUE(rng[2] >= (control$kappa_ceiling %||% 1e3) / 1.01)
  )
}

# round14 C1: posterior state probabilities of an ev = "gpd" fit, from the
# C++ E-step at `par` (update_bfgs_fun() with no Newton steps). Since round 15
# E2 the fit uses the R E-step; this is the reference it is tested against.
evinf_gpd_responsibilities <- function(y, ext, par, C, family, control) {
  upd <- update_bfgs_fun(
    par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB, par$Alpha.NB,
    par$Beta.PL, C, ext$zc, ext$pl_mult, ext$nb, ext$pl, y,
    control$max.upd.par.nb, 0L, ext$offset, ext$offset_zc, ext$offset_pl_mult,
    ext$weights, evinf_family_count_code(family), TRUE,
    evinf_family_zero_code(family), ext$has_weights, 1L, ext$sc, par$Beta.Scale,
    ext$offset_sc, control$kappa_floor %||% 0.1, FALSE,
    control$kappa_ceiling %||% 1e3
  )
  resp <- upd$resp
  colnames(resp) <- c("zero", "count", "evi")
  resp
}
