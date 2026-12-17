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

# Is every row's kappa_i / C_EV, at scale coefficients `beta_sc`, inside
# [kappa_floor, kappa_ceiling] (to rounding)?
evinf_scale_feasible <- function(ext, beta_sc, control) {
  t <- drop(ext$sc %*% beta_sc) + ext$offset_sc
  min(t) >= log(control$kappa_floor %||% 0.1) - 1e-10 &&
    max(t) <= log(control$kappa_ceiling %||% 1e3) + 1e-10
}

# The profile log-likelihood over `cand` under the absolute convention: at
# each candidate C, `par` with the scale intercept shifted by log(par$C / C)
# (evinf_shift_scale()), every other parameter held. -Inf where the shifted
# scale leaves [kappa_floor, kappa_ceiling]; NULL without an intercept.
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
  bad <- min(t) + shift < log(control$kappa_floor %||% 0.1) - 1e-10 |
    max(t) + shift > log(control$kappa_ceiling %||% 1e3) + 1e-10
  ll[bad | !is.finite(ll)] <- -Inf
  ll
}

# The C_EV update of the ascent under both conventions (round15 0.2): `rel`
# is em_profile_c()'s profile at `par` (kappa / C_EV held). Returns the
# better of the two at each candidate (`loglik`), the maximiser (`c_hat`)
# and the parameters to continue from there (`par`, its scale intercept
# shifted when the absolute convention wins at c_hat).
evinf_c_update_both <- function(rel, y, x_obj, par, cand, family, control) {
  abs_ll <- evinf_profile_abs(y, x_obj, par, cand, family, control)
  rel_ll <- rel$profile$loglik
  if (is.null(abs_ll)) {
    return(list(loglik = rel_ll, c_hat = rel$c_hat, par = par, absolute = FALSE))
  }
  r <- replace(rel_ll, !is.finite(rel_ll), -Inf)
  both <- pmax(r, abs_ll)
  k <- which.max(both)
  c_hat <- cand[k]
  use_abs <- abs_ll[k] > r[k]
  out_par <- if (use_abs) evinf_shift_scale(par, par$C, c_hat, x_obj) else par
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
  shifted <- if (evinf_scale_intercept(ext) > 0L) {
    evinf_shift_scale(ini, ini$C, C, ext)
  }
  if (is.null(shifted) || !evinf_scale_feasible(ext, shifted$Beta.Scale, control)) {
    return(rel)
  }
  ll_rel <- evinf_loglik_at(y, x_obj, rel, family)
  ll_abs <- evinf_loglik_at(y, x_obj, shifted, family)
  if (isTRUE(ll_abs > ll_rel) || (!is.finite(ll_rel) && is.finite(ll_abs))) shifted else rel
}
