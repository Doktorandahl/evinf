# The exact profile likelihood in C_EV (round13d A1).
#
# em_profile_c() (the ECME update inside em_fit()) evaluates the
# log-likelihood over the C_EV candidates with every other parameter held
# fixed: a *conditional* profile. The functions here compute the *exact*
# profile instead: for each candidate C, the EM is run to convergence at that
# fixed C, so loglik(C) is the maximum over the other parameters. They are
# shared by the diagnostic c_profile_full() and by evinf_control(c_search =
# "profile") (R/em_c_search.R).

# The component design matrices of a fitted object, in the x.obj shape
# em_fit() / em_fit_fixed_c() take (as bootrun_evzinb() builds it, without
# the resampling).
evinf_object_xobj <- function(object) {
  n <- length(object$data$y)
  list(
    X.multinom.ZC  = object$data$x.multinom.zc,
    X.multinom.PL  = object$data$x.multinom.pl,
    X.NB           = object$data$x.nb,
    X.PL           = object$data$x.pl,
    offset.nb      = object$offset_nb %||% rep(0, n),
    offset.zc      = object$offset_zc %||% rep(0, n),
    offset.pl_mult = object$offset_pl_mult %||% rep(0, n),
    weights        = object$weights %||% rep(1, n),
    has_weights    = isTRUE(object$has_weights),
    # round14 A2: the scale design of an ev = "gpd" fit (NULL otherwise, as
    # em_extend_design() expects).
    X.Scale        = object$data$x.sc,
    offset.sc      = if (!is.null(object$data$x.sc)) object$offset_sc %||% rep(0, n)
  )
}

# A fitted object's estimates as an em_fit() starting-value list.
evinf_object_ini_val <- function(object) {
  list(
    Beta.multinom.ZC = as.numeric(object$coef$Beta.multinom.ZC),
    Beta.multinom.PL = as.numeric(object$coef$Beta.multinom.PL),
    Beta.NB          = as.numeric(object$coef$Beta.NB),
    Alpha.NB         = object$coef$Alpha.NB %||% object$control$init.Alpha.NB %||% 0.01,
    Beta.PL          = as.numeric(object$coef$Beta.PL),
    C                = object$coef$C,
    Beta.Scale       = if (!is.null(object$coef$Beta.Scale)) as.numeric(object$coef$Beta.Scale)
  )
}

# The default candidate set of c_profile_full(): every unique observed value
# in the default data-driven c.lim (evinf_c_lim_default()), from the median of
# the positive counts up to, but not including, the 10th largest observation.
evinf_wide_c_candidates <- function(y) {
  y <- y[is.finite(y)]
  if (!any(y > 0)) {
    return(numeric(0))
  }
  suppressWarnings(em_c_candidates(y, evinf_c_lim_default(y), FALSE))
}

# The candidate set an exact profile searches: the wide set above together
# with the c.lim grid the fit itself searched, so the fitted C_EV is always on
# the profile (on small data the wide set can stop short of it: on genevzinb2
# the 10th-largest observation is 184, the default fit's C_EV).
evinf_profile_candidates <- function(y, c.lim = NULL) {
  own <- if (is.null(c.lim)) numeric(0) else
    suppressWarnings(em_c_candidates(y, c.lim, FALSE))
  sort(unique(c(evinf_wide_c_candidates(y), own)))
}

# The log-likelihood at a parameter list (as em_fit() recomputes it, audit 2.13).
evinf_loglik_at <- function(y, x.obj, par, family) {
  ext <- em_extend_design(x.obj, length(y))
  log_lik_fun(
    par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB,
    par$Alpha.NB, par$Beta.PL, par$C,
    ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
    ext$offset_zc, ext$offset_pl_mult, ext$weights, evinf_family_count_code(family),
    evinf_family_zero_code(family), ext$has_weights,
    # round14 B3: the scale block of an ev = "gpd" fit (NULL, unread, otherwise).
    evinf_family_ev_code(family), ext$sc, par$Beta.Scale, ext$offset_sc
  )
}

# One point of the exact profile: the EM run to convergence at a fixed C
# (em_fit_fixed_c(), console output captured), starting from `ini.val`. Top
# level so evinf_pmap() ships nothing but its arguments (round13b B2).
evinf_fit_at_c <- function(C, y, x.obj, ini.val, control, fixed_zc, family,
                           abandon = NULL) {
  # round15 0.2: a gpd start carried from another C_EV keeps whichever of
  # kappa / C_EV or kappa gives the higher log-likelihood at C (for
  # ev = "pareto", exactly ini.val$C <- C).
  ini.val <- evinf_start_at_c(ini.val, C, y, x.obj, family, control)
  est <- NULL
  utils::capture.output(
    est <- em_fit_fixed_c(y, x.obj, ini.val, control, fixed_zc = fixed_zc,
                          family = family, abandon = abandon)
  )
  par <- est$par.mat
  ext <- em_extend_design(x.obj, length(y))
  alpha <- as.numeric(exp(ext$pl %*% par$Beta.PL))
  list(
    C = C,
    loglik = evinf_loglik_at(y, x.obj, par, family),
    converged = isTRUE(est$converge),
    min_alpha_pl = min(alpha),
    n_ge_C = sum(y >= C),
    # The iteration cap the fit ran under (round13f A2): with it, a fit that
    # did not converge can be told apart as stopped by a search's cap.
    maxit = control$max.no.em.steps,
    abandoned = isTRUE(est$abandoned),
    par = par
  )
}

# Bind a list of evinf_fit_at_c() results into the profile tibble.
evinf_profile_tibble <- function(fits) {
  tibble::tibble(
    C            = vapply(fits, `[[`, numeric(1), "C"),
    loglik       = vapply(fits, `[[`, numeric(1), "loglik"),
    converged    = vapply(fits, `[[`, logical(1), "converged"),
    min_alpha_pl = vapply(fits, `[[`, numeric(1), "min_alpha_pl"),
    n_ge_C       = vapply(fits, function(f) as.integer(f$n_ge_C), integer(1))
  )
}

#' The exact profile log-likelihood in C_EV
#'
#' For each candidate \eqn{C_{EV}}, runs the EM to convergence at that fixed
#' threshold (\code{\link{em_fit_fixed_c}}), warm-started from the fitted
#' object's estimates, and records the log-likelihood there. Unlike
#' \code{\link{c_profile}()}, which holds every other parameter at its final
#' estimate, this is the true profile likelihood: its maximiser is the
#' maximum-likelihood \eqn{C_{EV}} over the candidates.
#'
#' @param object A fitted \code{evzinb} / \code{evinb} model.
#' @param candidates Candidate \eqn{C_{EV}} values. \code{NULL} (the default)
#'   uses every unique observed response value from the median of the positive
#'   counts up to, but not including, the 10th-largest observation, together
#'   with the fit's own \code{c.lim} candidates.
#' @param seed Seed for \code{\link{evinf_pmap}()} (the fits are
#'   deterministic; the seed only fixes the parallel RNG streams).
#' @param verbose Show a progress bar.
#'
#' @return A tibble with columns \code{C}, \code{loglik}, \code{converged}
#'   (the EM at that \code{C} stopped on the tolerance), \code{min_alpha_pl}
#'   (the smallest fitted Pareto shape) and \code{n_ge_C} (observations at or
#'   above \code{C}).
#' @keywords internal
#' @noRd
c_profile_full <- function(object, candidates = NULL, seed = 1L, verbose = FALSE) {
  if (!inherits(object, c("evzinb", "evinb"))) {
    stop("`object` must be a fitted evzinb / evinb model.", call. = FALSE)
  }
  y <- as.numeric(object$data$y)
  if (is.null(candidates)) {
    candidates <- evinf_profile_candidates(y, object$control$c.lim)
  }
  candidates <- sort(unique(as.numeric(candidates)))
  if (!length(candidates)) {
    stop("No candidate C_EV values.", call. = FALSE)
  }
  fits <- evinf_pmap(
    candidates, evinf_fit_at_c,
    y = y, x.obj = evinf_object_xobj(object),
    ini.val = evinf_object_ini_val(object),
    control = object$control, fixed_zc = inherits(object, "evinb"),
    family = object$family %||% evinf_family(),
    seed = seed, label = "C_EV candidate", verbose = verbose,
    chunk_size = object$control$chunk_size
  )
  evinf_profile_tibble(fits)
}
