# Estimation internals: the scale of an ev = "gpd" fit as C_EV moves
# (round15 0.2, decision D14).
#
# The scale enters as kappa_i = C_EV * exp(z_i' delta + offset_i), so a
# parameter list carried from one C_EV to another can keep either
#   * kappa_i / C_EV fixed (delta unchanged: the "relative" convention, the
#     only one until round 15), or
#   * kappa_i itself fixed (the scale intercept shifted by
#     log(C_from / C_to): the "absolute" convention).
# The fitted scale depends strongly on C_EV (hks: delta_0 0.21 at C_EV = 195,
# 0.74 at 147, i.e. kappa near 240 and 310), so carrying kappa / C_EV across
# C_EV biases every comparison toward the C_EV the scale was fitted at. On
# hks round 14's search ended at 147, below the gpd model's own value at 195.
# Wherever a gpd fit moves C_EV -- the profile screen, the ascent's C_EV
# update, the warm starts of the profile search -- both conventions are
# evaluated and the better is used. Both are valid parameter points, so the
# log-likelihood stays non-decreasing.
#
# control$scale_shift = FALSE (internal, undocumented) restores the
# relative convention alone, for comparison with round 14.

# Does this fit move C_EV under both conventions? Not for ev = "pareto", not
# under fix_scale (the scale is held at its start, the Pareto model), and not
# when switched off.
evinf_scale_shift_on <- function(family, control) {
  evinf_is_gpd(family) && !isFALSE(control$scale_shift) &&
    !isTRUE(control$fix_scale)
}

# The (1-based) intercept column of an extended scale design (an all-ones
# column), or 0L when there is none.
evinf_scale_intercept <- function(ext) {
  if (is.null(ext$sc) || !nrow(ext$sc)) {
    return(0L)
  }
  ones <- which(colSums(ext$sc != 1) == 0)
  if (length(ones)) as.integer(ones[1]) else 0L
}

# Once per session: a scale design without an intercept column has no
# absolute convention (the shift cannot be represented).
evinf_scale_shift_unavailable <- function(verbose = TRUE) {
  if (verbose && !isTRUE(.evinf_session$scale_shift_msg)) {
    .evinf_session$scale_shift_msg <- TRUE
    message("evinf: the scale design has no intercept column, so moving C_EV keeps ",
            "kappa / C_EV fixed only (the absolute-kappa convention needs an intercept).")
  }
  invisible(NULL)
}

#' Shift a gpd fit's scale intercept so that its absolute scale is kept as
#' C_EV moves
#'
#' Returns \code{par} at \code{C_to} with the scale intercept shifted by
#' \code{log(C_from / C_to)}: every observation's \eqn{\kappa_i =
#' C_{EV} \exp(z_i'\delta + o_i)} is then what it was at \code{C_from}
#' (round15 0.2, D14).
#'
#' @param par A parameter list with \code{Beta.Scale}.
#' @param C_from,C_to The C_EV the parameters were fitted at, and the one to
#'   move to.
#' @param x_obj The design list (\code{X.Scale} present), or its extended
#'   form from \code{\link{em_extend_design}()}.
#' @return \code{par} with \code{C = C_to} and the shifted intercept, or
#'   \code{NULL} when the scale design has no intercept column.
#' @keywords internal
evinf_shift_scale <- function(par, C_from, C_to, x_obj) {
  ext <- if (!is.null(x_obj$sc)) x_obj else
    em_extend_design(x_obj, NROW(x_obj$X.Scale))
  j <- evinf_scale_intercept(ext)
  if (j == 0L) {
    evinf_scale_shift_unavailable()
    return(NULL)
  }
  par$Beta.Scale[j] <- par$Beta.Scale[j] + log(C_from / C_to)
  par$C <- C_to
  par
}

# round15b A1 (D19): the rows on which kappa_floor and kappa_ceiling bind,
# those with y >= C_EV. Only they carry EV-state likelihood; every other
# row's EV responsibility is zero, so its kappa_i never enters the fit, and
# bounding it would let covariate values of rows below C_EV (hks: the
# largest troopLag) truncate the scale coefficients. In a bootstrap
# replicate, `y` is the resample's, so rows count with their multiplicity.
evinf_kappa_rows <- function(y, C) {
  y >= C
}

# Is every bounded row's kappa_i / C_EV, at scale coefficients `beta_sc`,
# inside [kappa_floor, kappa_ceiling] (to rounding)? round15b A1: `rows`
# (logical, NULL for all) are the bounded rows (evinf_kappa_rows()).
evinf_scale_feasible <- function(ext, beta_sc, control, rows = NULL) {
  t <- drop(ext$sc %*% beta_sc) + ext$offset_sc
  if (!is.null(rows)) {
    t <- t[rows]
  }
  if (!length(t)) {
    return(TRUE)
  }
  min(t) >= log(control$kappa_floor %||% 0.1) - 1e-10 &&
    max(t) <= log(control$kappa_ceiling %||% 1e3) + 1e-10
}

# round15b A1: for each candidate C_EV in `cand`, the smallest and largest
# t_i = log(kappa_i / C_EV) over the rows with y_i >= C (the rows bounded at
# that candidate): a two-column matrix, Inf / -Inf where no row qualifies.
evinf_t_range_by_c <- function(t, y, cand) {
  o <- order(y, decreasing = TRUE)
  lo <- cummin(t[o])
  hi <- cummax(t[o])
  # the number of rows with y >= C
  k <- length(y) - findInterval(cand, sort(y), left.open = TRUE)
  cbind(lo = ifelse(k > 0, lo[pmax(k, 1L)], Inf),
        hi = ifelse(k > 0, hi[pmax(k, 1L)], -Inf))
}

# round15b A1: the shift of the scale intercept that evinf_feasible_scale()
# would apply at each candidate C_EV, given t_i = log(kappa_i / C_EV) on
# every row: lower the bounded rows to the ceiling, then raise them to the
# floor (the floor wins). Zero where the bounded rows are already inside.
evinf_projection_shift <- function(t, y, cand, control) {
  r <- evinf_t_range_by_c(t, y, cand)
  lf <- log(control$kappa_floor %||% 0.1)
  lc <- log(control$kappa_ceiling %||% 1e3)
  over <- pmax(r[, "hi"] - lc, 0)
  short <- pmax(lf - (r[, "lo"] - over), 0)
  out <- short - over
  out[!is.finite(out)] <- 0
  out
}

# round15b A1: the profile log-likelihood over `cand` under the relative
# convention (kappa / C_EV held, em_profile_c()'s `rel_ll`), where a
# candidate's bounded rows (y >= C) leave [kappa_floor, kappa_ceiling] at
# `par` evaluated instead at the feasible start a fit there would use (the
# scale intercept shifted by evinf_projection_shift()). Under round 15's
# all-row bounds every candidate was feasible at a feasible `par`; now a
# smaller C_EV brings rows into the bounded set. Returns the log-likelihood
# and the shift per candidate.
evinf_profile_rel <- function(rel_ll, y, x_obj, par, cand, family, control) {
  ext <- em_extend_design(x_obj, length(y))
  t <- drop(ext$sc %*% par$Beta.Scale) + ext$offset_sc
  shift <- evinf_projection_shift(t, y, cand, control)
  move <- shift != 0
  if (any(move)) {
    rel_ll[move] <- as.numeric(log_lik_profile_gpd_shift(
      par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB, par$Alpha.NB,
      par$Beta.PL, cand[move],
      ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
      ext$offset_zc, ext$offset_pl_mult, ext$weights, evinf_family_count_code(family),
      evinf_family_zero_code(family), ext$has_weights,
      ext$sc, par$Beta.Scale, ext$offset_sc, 0L, shift[move]
    ))
  }
  list(loglik = rel_ll, shift = shift)
}

# The profile log-likelihood over `cand` under the absolute convention: at
# each candidate C, `par` with the scale intercept shifted by log(par$C / C)
# (evinf_shift_scale()), every other parameter held. -Inf where the shifted
# scale leaves [kappa_floor, kappa_ceiling] on the rows bounded at C (round15b
# A1: those with y >= C); NULL without an intercept.
evinf_profile_abs <- function(y, x_obj, par, cand, family, control) {
  ext <- em_extend_design(x_obj, length(y))
  j <- evinf_scale_intercept(ext)
  if (j == 0L) {
    evinf_scale_shift_unavailable()
    return(NULL)
  }
  shift <- log(par$C / cand)
  ll <- as.numeric(log_lik_profile_gpd_shift(
    par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB, par$Alpha.NB,
    par$Beta.PL, cand,
    ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
    ext$offset_zc, ext$offset_pl_mult, ext$weights, evinf_family_count_code(family),
    evinf_family_zero_code(family), ext$has_weights,
    ext$sc, par$Beta.Scale, ext$offset_sc, j - 1L, shift
  ))
  t <- drop(ext$sc %*% par$Beta.Scale) + ext$offset_sc
  r <- evinf_t_range_by_c(t, y, cand)
  bad <- r[, "lo"] + shift < log(control$kappa_floor %||% 0.1) - 1e-10 |
    r[, "hi"] + shift > log(control$kappa_ceiling %||% 1e3) + 1e-10
  ll[bad | !is.finite(ll)] <- -Inf
  ll
}

# The C_EV update of the ascent under both conventions (round15 0.2): `rel`
# is em_profile_c()'s profile at `par` (kappa / C_EV held). Returns the
# better of the two at each candidate (`loglik`), the maximiser (`c_hat`)
# and the parameters to continue from there (`par`, its scale intercept
# shifted when the absolute convention wins at c_hat). round15b A1: the
# relative convention is evaluated at the feasible start for each
# candidate's bounded rows (evinf_profile_rel()), and the parameters carry
# that start's shift when it wins; with `absolute = FALSE` (the shift off,
# control$scale_shift = FALSE) only the relative convention is weighed.
evinf_c_update_both <- function(rel, y, x_obj, par, cand, family, control,
                                absolute = TRUE) {
  pr <- evinf_profile_rel(rel$profile$loglik, y, x_obj, par, cand, family, control)
  rel_ll <- pr$loglik
  abs_ll <- if (absolute) evinf_profile_abs(y, x_obj, par, cand, family, control)
  r <- replace(rel_ll, !is.finite(rel_ll), -Inf)
  if (is.null(abs_ll)) {
    abs_ll <- rep(-Inf, length(cand))
  }
  both <- pmax(r, abs_ll)
  if (all(!is.finite(both))) {
    return(list(loglik = rel_ll, c_hat = rel$c_hat, par = par, absolute = FALSE))
  }
  k <- which.max(both)
  c_hat <- cand[k]
  use_abs <- abs_ll[k] > r[k]
  out_par <- par
  if (use_abs) {
    out_par <- evinf_shift_scale(par, par$C, c_hat, x_obj)
  } else if (pr$shift[k] != 0) {
    out_par$Beta.Scale[1] <- out_par$Beta.Scale[1] + pr$shift[k]
  }
  # Where neither convention is finite, keep em_profile_c()'s value (NaN or
  # -Inf), as the ascent records it.
  both[!is.finite(both)] <- rel_ll[!is.finite(both)]
  list(loglik = both, c_hat = c_hat, par = out_par, absolute = use_abs)
}

# The starting values of a fit at `C` from parameters fitted at another C_EV
# (round15 0.2): the convention that gives the higher log-likelihood at `C`,
# one evaluation each. Ties, and a shift that is infeasible or impossible,
# keep kappa / C_EV fixed (the round 14 start).
evinf_start_at_c <- function(ini, C, y, x_obj, family, control) {
  rel <- ini
  rel$C <- C
  if (!evinf_scale_shift_on(family, control) || is.null(ini$C) ||
      isTRUE(ini$C == C) || is.null(ini$Beta.Scale)) {
    return(rel)
  }
  ext <- em_extend_design(x_obj, length(y))
  # round15b A1: both starts are compared at C's bounded rows (y >= C): the
  # relative one made feasible there, as em_fit_fixed_c() would, and the
  # shifted one only if it already is.
  rows <- evinf_kappa_rows(y, C)
  rel$Beta.Scale <- evinf_feasible_scale(ext, rel$Beta.Scale,
                                         control$kappa_floor %||% 0.1,
                                         control$kappa_ceiling %||% 1e3, rows = rows)
  shifted <- if (evinf_scale_intercept(ext) > 0L) {
    evinf_shift_scale(ini, ini$C, C, ext)
  }
  if (is.null(shifted) ||
      !evinf_scale_feasible(ext, shifted$Beta.Scale, control, rows = rows)) {
    return(rel)
  }
  ll_rel <- evinf_loglik_at(y, x_obj, rel, family)
  ll_abs <- evinf_loglik_at(y, x_obj, shifted, family)
  if (isTRUE(ll_abs > ll_rel) || (!is.finite(ll_rel) && is.finite(ll_abs))) shifted else rel
}
