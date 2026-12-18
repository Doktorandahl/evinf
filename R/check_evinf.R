# Diagnostics: a single convergence/health report (round10 G.4, audit §5.10).

#' Diagnostic report for a fitted evzinb / evinb model
#'
#' A single report gathering the convergence and health checks otherwise
#' spread across \code{print()}, \code{glance()} and \code{failed_bootstraps()}:
#' EM and \eqn{C_{EV}}-profile convergence, whether \eqn{C_{EV}} landed on a
#' candidate-grid boundary (full sample and across bootstrap replicates), the
#' smallest fitted Pareto shape against \code{alpha_pl_floor}, failed and
#' degenerate bootstrap replicates, start agreement (see \code{n_starts} in
#' \code{\link{evinf_control}}), and, for the block bootstrap schemes, the
#' out-of-bag row fraction.
#'
#' For an \code{evinf_family(ev = "gpd")} fit (round 15) five more rows follow:
#' \itemize{
#'   \item the scale \eqn{\kappa_i} at its floor (\code{kappa_floor} in
#'     \code{\link{evinf_control}}; a warning) for any exceedance
#'     \eqn{y \ge C_{EV}}, the rows the bounds bind on (round 15b);
#'   \item the scale at its ceiling (\code{kappa_ceiling}; a note: the EV tail
#'     is then close to geometric) for any exceedance;
#'   \item rows below \eqn{C_{EV}} whose \eqn{\kappa_i} lies outside
#'     \code{[kappa_floor, kappa_ceiling]} (a note, round 15b): they never
#'     enter the EV likelihood, so the bounds do not apply to them, and their
#'     scale is an extrapolation of the scale's covariates, which
#'     \code{predict()} does not clamp;
#'   \item an EV-state mass at \eqn{C_{EV}},
#'     \eqn{P(Y = C_{EV} \mid EV) = 1 - (\kappa_i/(\kappa_i + 1))^{\alpha_i}},
#'     above 0.25 for any row (a note);
#'   \item a flat \eqn{C_{EV}} profile (a note): the candidates of the stored
#'     exact profile within 1.92 log-likelihood units of its maximum (the 95\%
#'     profile-likelihood interval, \eqn{\chi^2_1(0.95)/2}) span more than a
#'     factor of 1.5 in \eqn{C_{EV}}. Checked only when an exact profile is
#'     stored (\code{c_search = "profile"}, the default).
#' }
#'
#' @param object A fitted \code{evzinb} / \code{evinb} model.
#' @return A classed tibble (\code{"evinf_check"}) with columns \code{check},
#'   \code{status} (\code{"ok"}, \code{"note"} or \code{"warning"}) and
#'   \code{detail} (a one-line description, with a suggestion for anything
#'   not \code{"ok"}).
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here. The ascent, and the tolerance
#' # before round 13j (max.diff.par = 0.01; the default is 1e-3, see
#' # ?evinf_control), keep this example fast.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
#'                 boot_seed = 1, control = evinf_control(c_search = "ascent",
#'                                                        max.diff.par = 0.01))
#' check_evinf(model)
#' }
check_evinf <- function(object) {
  if (!inherits(object, c("evzinb", "evinb"))) {
    stop("`object` must be a fitted evzinb / evinb model.", call. = FALSE)
  }
  rows <- list()
  add <- function(check, status, detail) {
    rows[[length(rows) + 1L]] <<- tibble::tibble(check = check, status = status, detail = detail)
  }

  # --- EM / C_EV-profile convergence ----------------------------------------
  # round13i C2: a full-sample fit em_fit() flagged degenerate (stopped on
  # max.no.em.steps, or ended below its starting log-likelihood) says why.
  em_ok <- isTRUE(object$converge) && !isTRUE(object$degenerate)
  add("EM converged", if (em_ok) "ok" else "warning",
      if (em_ok) {
        "The EM algorithm converged."
      } else if (!is.null(object$degenerate_reason)) {
        paste0("The fit is flagged degenerate: ", object$degenerate_reason,
               ". Try c_search = \"profile\" (the default), a wider c.lim, or a larger max.no.em.steps in evinf_control().")
      } else {
        "The EM algorithm did not converge -- see $converge, $c_converged and raise max.diff.par/max.no.em.steps/max.c.iter in evinf_control() if needed."
      })

  c_converged <- if (is.null(object$c_converged)) NA else isTRUE(object$c_converged)
  add("C_EV profile converged (convergence phase)",
      if (is.na(c_converged)) "note" else if (c_converged) "ok" else "warning",
      if (is.na(c_converged)) {
        "Not recorded on this fit (fitted before this field existed)."
      } else if (c_converged) {
        "The C_EV profile settled within max.c.iter."
      } else {
        "The C_EV profile did not settle within max.c.iter (kept oscillating between candidates) -- consider raising max.c.iter in evinf_control()."
      })

  c_warmup_capped <- isTRUE(object$c_warmup_capped)
  add("C_EV profile converged (warm-up phase)",
      if (c_warmup_capped) "note" else "ok",
      if (c_warmup_capped) {
        "The warm-up phase hit max.c.iter without settling -- usually harmless (a short exploratory phase) if the convergence phase above settled."
      } else {
        "The warm-up phase settled within max.c.iter."
      })

  # --- C_EV on a candidate-grid boundary ------------------------------------
  on_boundary <- !is.null(object$c_profile) &&
    (object$coef$C <= min(object$c_profile$c) || object$coef$C >= max(object$c_profile$c))
  n_c_bnd <- object$n_c_on_boundary
  n_boot_total <- if (is.null(object$bootstraps)) NA_integer_ else length(object$bootstraps)
  # round13d B2: a C_EV on the edge of c.lim, in the full sample or in more
  # than a quarter of the bootstrap replicates, suggests the optimum lies
  # outside c.lim or that the coordinate ascent stopped short of it.
  boot_share_bnd <- if (isTRUE(n_c_bnd > 0) && isTRUE(n_boot_total > 0)) {
    n_c_bnd / n_boot_total
  } else {
    0
  }
  many_boot_bnd <- boot_share_bnd > 0.25
  # round13e B5: under c_boot_search = "window" a replicate's C_EV on the edge
  # of its own window says the window was too narrow for that resample.
  n_win <- evinf_c_window_edge_count(object$bootstraps)
  many_win_edge <- isTRUE(n_win$n > 0) && n_win$edge / n_win$n > 0.25
  profile <- identical(object$control$c_search, "profile")
  suggestion <- if (profile) {
    " Consider a wider c.lim in evinf_control()."
  } else {
    paste0(" Consider c_search = \"profile\" (an exact-profile search for C_EV, ",
           "the default) or a wider c.lim in evinf_control().")
  }
  boundary_detail <- if (on_boundary) {
    paste0("The fitted C_EV (", object$coef$C, ") lies on the edge of the candidate range.")
  } else {
    "The fitted C_EV lies inside the candidate range."
  }
  if (isTRUE(n_c_bnd > 0)) {
    boundary_detail <- paste0(boundary_detail, " ", n_c_bnd, " of ", n_boot_total,
                              " bootstrap replicates ",
                              if (on_boundary) "also " else "",
                              "landed on a boundary.")
  }
  if (on_boundary || many_boot_bnd) {
    boundary_detail <- paste0(boundary_detail, suggestion)
  }
  if (isTRUE(n_win$n > 0)) {
    boundary_detail <- paste0(
      boundary_detail, " ", n_win$edge, " of ", n_win$n,
      " bootstrap replicates' C_EV lies on the edge of its search window",
      if (many_win_edge) {
        paste0(" -- the window may be too narrow; consider a larger ",
               "c_profile_window, or c_boot_search = \"ascent\".")
      } else {
        "."
      }
    )
  }
  add("C_EV on candidate-grid boundary",
      if (on_boundary) "warning" else if (many_boot_bnd || many_win_edge) "note" else "ok",
      boundary_detail)

  # --- Fitted Pareto shape vs the floor -------------------------------------
  min_alpha_pl <- if (is.null(object$fitted$alpha.pl)) NA_real_ else min(object$fitted$alpha.pl)
  alpha_pl_floor <- object$control$alpha_pl_floor %||% 0.01
  collapsed <- isTRUE(is.finite(min_alpha_pl) && min_alpha_pl < alpha_pl_floor)
  add("Fitted Pareto shape (alpha_pl) not collapsed",
      if (is.na(min_alpha_pl)) "note" else if (collapsed) "warning" else "ok",
      if (is.na(min_alpha_pl)) {
        "Not available on this fit."
      } else if (collapsed) {
        paste0("min(alpha_pl) = ", signif(min_alpha_pl, 3), " is below alpha_pl_floor = ",
              alpha_pl_floor, "; predictions involving it are floored. See glance()$min_alpha_pl and predict(type = 'explog')'s warning.")
      } else {
        paste0("min(alpha_pl) = ", signif(min_alpha_pl, 3), ", above the floor.")
      })

  # --- Bootstrap replicates -------------------------------------------------
  boot <- evinf_boot_counts(object)
  if (is.na(boot$n_bootstraps)) {
    add("Bootstrap replicates usable", "note", "This model was fitted without bootstrapping.")
  } else {
    n_bad <- boot$n_failed_bootstraps + boot$n_degenerate_bootstraps
    add("Bootstrap replicates usable",
        if (n_bad == 0) "ok" else "note",
        paste0(boot$n_bootstraps, " usable of ", boot$n_bootstraps + n_bad, " (",
              boot$n_failed_bootstraps, " failed, ", boot$n_degenerate_bootstraps,
              " degenerate)",
              if (n_bad > 0) " -- see failed_bootstraps() for the details." else ".",
              # round13c C: what a degenerate share usually means.
              if (boot$n_degenerate_bootstraps > 0)
                paste0(" A high degenerate share signals a thin tail sample: few ",
                       "observations at or above C_EV in many resamples, too few ",
                       "to pin down the Pareto shape (consider a simpler ",
                       "formula_pareto).")))
  }

  # --- Multiple starts -------------------------------------------------------
  if (!is.null(object$starts)) {
    st <- evinf_n_starts_at_best(object)
    frac_at_best <- st$n_starts_at_best / st$n_starts
    add("Multiple starts agree",
        if (frac_at_best >= 0.5) "ok" else "note",
        paste0(st$n_starts_at_best, " of ", st$n_starts,
              " starts reached the best log-likelihood (within 1e-4).",
              if (frac_at_best < 0.5) {
                " Most starts landed elsewhere -- the likelihood surface may have multiple local optima; consider more starts (n_starts in evinf_control())."
              } else {
                ""
              }))
  }

  # --- Out-of-bag fraction, for the block schemes ---------------------------
  if (isTRUE(object$bootstrap_scheme %in% c("moving_block", "stationary"))) {
    oob <- evinf_oob_fraction_summary(object)
    add("Out-of-bag fraction (block scheme)", "note",
        if (is.na(oob$oob_fraction_mean)) {
          "Not available (no usable bootstrap replicates)."
        } else {
          paste0("mean ", signif(oob$oob_fraction_mean, 3), " (range ",
                signif(oob$oob_fraction_min, 3), "-", signif(oob$oob_fraction_max, 3),
                ") of rows left out per replicate under bootstrap_scheme = \"",
                object$bootstrap_scheme, "\" -- overlapping blocks leave out less than i.i.d. resampling, so out-of-bag error from it is optimistic.")
        })
  }

  # --- The GPD EV state (round15 G1) ----------------------------------------
  # Only for an ev = "gpd" fit, so a Pareto fit's report is unchanged.
  if (evinf_is_gpd(object)) {
    for (r in evinf_check_gpd_rows(object)) add(r$check, r$status, r$detail)
  }

  out <- dplyr::bind_rows(rows)
  class(out) <- c("evinf_check", class(out))
  out
}

# round15 G1: check_evinf()'s rows for an ev = "gpd" fit -- the scale at its
# floor or ceiling, the EV mass at C_EV, and a flat C_EV profile.
evinf_check_gpd_rows <- function(object) {
  out <- list()
  add <- function(check, status, detail) {
    out[[length(out) + 1L]] <<- list(check = check, status = status, detail = detail)
  }
  ep <- evinf_ev_params(object)
  kr <- ep[, "kappa_ratio"]
  C <- object$coef$C
  y <- object$data$y
  kf <- object$control$kappa_floor %||% 0.1
  kc <- object$control$kappa_ceiling %||% 1e3

  # round15b A1/A2: the bounds bind on the rows with y >= C_EV only (the
  # rows with EV-state likelihood), so the floor and ceiling rows look at
  # those (the same 1% tolerance as the fit's kappa_at_floor and
  # kappa_at_ceiling flags), and a third row counts the other rows whose
  # kappa lies outside the bounds: a covariate extrapolation, not a fit.
  exc <- y >= C
  kr_exc <- kr[exc]
  n_exc <- sum(exc)
  plural <- function(k, one, many) if (k == 1) one else many
  at_floor <- kr_exc <= kf * 1.01
  if (any(at_floor)) {
    k <- sum(at_floor)
    add("GPD scale (kappa) above its floor", "warning", paste0(
      k, " of the ", n_exc, " exceedances (y >= C_EV) ", plural(k, "has", "have"),
      " kappa / C_EV at the floor (kappa_floor = ", kf, "): the EV state puts ",
      "much of its mass on C_EV itself, which a heaped C_EV value can drive. ",
      "Consider a larger lower limit for C_EV (c.lim in evinf_control()) or ",
      "a smaller kappa_floor."))
  } else {
    add("GPD scale (kappa) above its floor", "ok", paste0(
      "min kappa / C_EV over the exceedances (y >= C_EV) = ", signif(min(kr_exc), 3),
      ", above kappa_floor = ", kf, "."))
  }

  at_ceiling <- kr_exc >= kc / 1.01
  if (any(at_ceiling)) {
    k <- sum(at_ceiling)
    add("GPD scale (kappa) below its ceiling", "note", paste0(
      "The EV tail is close to geometric (exponential); the scale is at ",
      "kappa_ceiling (kappa / C_EV = ", kc, ") for ", k, " of the ", n_exc,
      " exceedances (y >= C_EV). Compare with the Pareto fit ",
      "(lr_test(restrict = \"pure_pareto\")) and with a count-only model ",
      "(compare_models())."))
  } else {
    add("GPD scale (kappa) below its ceiling", "ok", paste0(
      "max kappa / C_EV over the exceedances (y >= C_EV) = ", signif(max(kr_exc), 3),
      ", below kappa_ceiling = ", kc, "."))
  }

  kr_below <- kr[!exc]
  out_below <- kr_below < kf | kr_below > kc
  if (any(out_below)) {
    k <- sum(out_below)
    add("GPD scale inside its bounds below C_EV", "note", paste0(
      k, plural(k, " row", " rows"), " below C_EV ", plural(k, "has", "have"),
      " kappa / C_EV outside [", kf, ", ", kc, "] (from ", signif(min(kr_below), 3),
      " to ", signif(max(kr_below), 3), "). The bounds bind only on the ",
      "exceedances, which alone carry EV-state likelihood; on ",
      plural(k, "this row", "these rows"), " kappa extrapolates the scale's ",
      "covariates beyond the exceedances' values, and predict() does not clamp it."))
  } else {
    add("GPD scale inside its bounds below C_EV", "ok", paste0(
      "Every row below C_EV has kappa / C_EV inside [", kf, ", ", kc, "]."))
  }

  # P(Y = C_EV | EV state) = 1 - (kappa / (kappa + 1))^alpha: the spike at
  # the threshold.
  mass <- -expm1(ep[, "alpha"] * log(ep[, "kappa"] / (ep[, "kappa"] + 1)))
  add("EV-state mass at C_EV", if (any(mass > 0.25)) "note" else "ok", paste0(
    "P(Y = C_EV | EV state) is at most ", signif(max(mass), 3),
    if (any(mass > 0.25)) {
      paste0(" (above 0.25 for ", sum(mass > 0.25), " row",
             if (sum(mass > 0.25) != 1) "s", "): the EV state puts much of its ",
             "mass on the threshold itself, which a heaped C_EV value can drive.")
    } else {
      ", at or below 0.25 for every row."
    }))

  fl <- evinf_flat_profile(object$c_profile, object$c_profile_type)
  if (is.null(fl)) {
    add("C_EV profile not flat", "note",
        "No exact C_EV profile is stored (c_search = \"ascent\"); not checked.")
  } else {
    add("C_EV profile not flat", if (fl$flat) "note" else "ok", paste0(
      "The C_EV candidates within 1.92 log-likelihood units of the maximum (a ",
      "95% profile interval) span [", fl$lo, ", ", fl$hi, "], a factor of ",
      signif(fl$ratio, 3),
      if (fl$flat) {
        paste0(" (> 1.5): the data barely identify C_EV, and the GPD scale and ",
               "C_EV trade off against each other along this ridge.")
      } else {
        " (<= 1.5)."
      }))
  }
  out
}

# The flat-profile rule (round15 G1): the stored exact-profile candidates
# within qchisq(0.95, 1) / 2 = 1.92 log-likelihood units of the maximum span
# more than a factor of 1.5 in C_EV. NULL without an exact profile.
evinf_flat_profile <- function(profile, type = "exact", width = 1.92, factor = 1.5) {
  if (is.null(profile) || !identical(type, "exact")) {
    return(NULL)
  }
  p <- profile[is.finite(profile$loglik), , drop = FALSE]
  if (!nrow(p)) {
    return(NULL)
  }
  near <- p$c[p$loglik >= max(p$loglik) - width]
  ratio <- max(near) / min(near)
  list(flat = ratio > factor, lo = min(near), hi = max(near), ratio = ratio)
}

#' @export
print.evinf_check <- function(x, ...) {
  cat("evinf diagnostic report\n")
  n_warn <- sum(x$status == "warning")
  n_note <- sum(x$status == "note")
  cat(sprintf("  %d check%s, %d warning%s, %d note%s\n\n",
             nrow(x), if (nrow(x) != 1) "s" else "",
             n_warn, if (n_warn != 1) "s" else "",
             n_note, if (n_note != 1) "s" else ""))
  icon <- c(ok = "[ok]", note = "[note]", warning = "[!!]")
  for (i in seq_len(nrow(x))) {
    cat(sprintf("%-8s %-50s\n", icon[[x$status[i]]], x$check[i]))
    cat("         ", x$detail[i], "\n", sep = "")
  }
  invisible(x)
}

# round13e B5: how many usable-or-not (but not failed) bootstrap replicates
# searched a C_EV window (c_boot_search = "window"), and how many of them
# ended on its edge. A window of a single candidate is not counted.
evinf_c_window_edge_count <- function(boots) {
  w <- Filter(function(b) !inherits(b, "try-error") && length(b$c_window) == 2L &&
                b$c_window[2] > b$c_window[1], boots %||% list())
  edge <- vapply(w, function(b) b$coef$C <= b$c_window[1] || b$coef$C >= b$c_window[2],
                 logical(1))
  list(n = length(w), edge = sum(edge))
}
