# Estimation internals: the exact-profile search for C_EV (round13d B1).
# See R/em_fit.R for the map of how the em_*.R files fit together, and
# R/c_profile_full.R for the exact-profile building blocks.
#
#   em_fit_search()
#     control$c_search == "ascent"  -> em_fit(), unchanged
#     control$c_search == "profile" ->
#       full sample: coarse grid + refinement (evinf_pmap())
#       bootstrap:   a local window around the full-sample C_EV (sequential)
#       then em_fit() from the best point found

# A coarse, quantile-spaced subset of the candidates (always including both
# ends).
evinf_coarse_c_grid <- function(cand, n) {
  if (length(cand) <= n) {
    return(cand)
  }
  unique(stats::quantile(cand, seq(0, 1, length.out = n), type = 1, names = FALSE))
}

# One exact-profile point from a list(C, ini) item, so each candidate can
# carry its own warm start through evinf_pmap().
evinf_fit_at_c_item <- function(item, y, x.obj, control, fixed_zc, family) {
  evinf_fit_at_c(item$C, y, x.obj, item$ini, control, fixed_zc, family)
}

# The starting values of a fixed-C fit's estimates (drop Props).
evinf_par_as_ini <- function(par) {
  par$Props <- NULL
  par
}

# The full-sample exact-profile search: the coarse grid from `ini.val`, then
# every candidate strictly between the coarse neighbours of the best
# `c_profile_refine` coarse points, each warm-started from the coarse fit it
# refines around.
evinf_profile_search_full <- function(y, x.obj, ini.val, control, fixed_zc,
                                      family, cand) {
  coarse <- evinf_coarse_c_grid(cand, control$c_profile_n)
  run <- function(items) {
    evinf_pmap(
      items, evinf_fit_at_c_item,
      y = y, x.obj = x.obj, control = control, fixed_zc = fixed_zc,
      family = family, seed = 1L, label = "C_EV candidate", verbose = FALSE,
      chunk_size = control$chunk_size
    )
  }
  fits <- run(lapply(coarse, function(C) list(C = C, ini = ini.val)))

  ll <- vapply(fits, `[[`, numeric(1), "loglik")
  ll[!is.finite(ll)] <- -Inf
  top <- utils::head(order(ll, decreasing = TRUE), control$c_profile_refine)
  items <- list()
  for (k in top) {
    lo <- if (k > 1L) coarse[k - 1L] else coarse[k]
    hi <- if (k < length(coarse)) coarse[k + 1L] else coarse[k]
    between <- cand[cand > lo & cand < hi & !(cand %in% coarse)]
    between <- setdiff(between, vapply(items, `[[`, numeric(1), "C"))
    ini_k <- evinf_par_as_ini(fits[[k]]$par)
    items <- c(items, lapply(between, function(C) list(C = C, ini = ini_k)))
  }
  if (length(items)) {
    fits <- c(fits, run(items))
  }
  fits
}

# The bootstrap-replicate search: the `c_profile_window` candidates either
# side of the full-sample C_EV (ini.val$C), each warm-started from the
# full-sample estimates, run sequentially inside the replicate.
evinf_profile_search_local <- function(y, x.obj, ini.val, control, fixed_zc,
                                       family, cand) {
  centre <- which.min(abs(cand - ini.val$C))
  w <- control$c_profile_window
  local <- cand[max(1L, centre - w):min(length(cand), centre + w)]
  lapply(local, evinf_fit_at_c, y = y, x.obj = x.obj, ini.val = ini.val,
         control = control, fixed_zc = fixed_zc, family = family)
}

#' Fit with the C_EV search control$c_search asks for (round13d B1)
#'
#' With \code{control$c_search = "ascent"} (the default), exactly
#' \code{\link{em_fit}()}. With \code{"profile"}, first the exact profile
#' likelihood in \eqn{C_{EV}} is computed (the EM run to convergence at each
#' candidate): over a coarse grid plus a refinement for the full sample
#' (\code{full_sample = TRUE}), over a window around \code{ini.val$C} for a
#' bootstrap replicate. Then \code{em_fit()} runs from the best point found,
#' and its conditional \code{c_profile} is replaced by the exact one.
#'
#' @inheritParams em_fit
#' @return \code{em_fit()}'s return list; under \code{"profile"} with
#'   \code{c_profile} the exact profile (columns \code{c}, \code{loglik},
#'   \code{converged}, \code{min_alpha_pl}, \code{n_ge_C}) and
#'   \code{c_profile_type = "exact"}.
#' @keywords internal
em_fit_search <- function(y, x.obj, ini.val, control,
                          model = c("evzinb", "evinb"), full_sample = TRUE,
                          family = evinf_family()) {
  model <- match.arg(model)
  if (!identical(control$c_search, "profile")) {
    return(em_fit(y, x.obj, ini.val, control, model = model,
                  full_sample = full_sample, family = family))
  }
  fixed_zc <- model == "evinb"
  cand <- suppressWarnings(em_c_candidates(y, control$c.lim, control$prune.c.range))
  if (!length(cand)) {
    stop("No candidate C_EV values in c.lim.", call. = FALSE)
  }
  search <- if (full_sample) evinf_profile_search_full else evinf_profile_search_local
  fits <- search(y, x.obj, ini.val, control, fixed_zc, family, cand)
  prof <- evinf_profile_tibble(fits)
  best <- which.max(replace(prof$loglik, !is.finite(prof$loglik), -Inf))
  if (!length(best) || !is.finite(prof$loglik[best])) {
    stop("The log-likelihood is NaN or infinite at every profiled C_EV ",
         "candidate. Try a different c.lim.", call. = FALSE)
  }
  start <- evinf_par_as_ini(fits[[best]]$par)

  # The data-driven range under "profile" is wide by design (evinf_resolve_c()),
  # and refits (lr_test(), compare_models()) inherit it as an explicit c.lim.
  # em_c_candidates()'s "more than 100 values" advice is about the cost of the
  # ascent's per-iteration grid, which here only polishes the profile's best
  # point, so it is muffled.
  fit <- withCallingHandlers(
    em_fit(y, x.obj, start, control, model = model,
           full_sample = full_sample, family = family),
    warning = function(w) {
      if (grepl("c.range contains more than 100 values", conditionMessage(w),
                fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
  ord <- order(prof$C)
  fit$c_profile <- data.frame(
    c = prof$C[ord], loglik = prof$loglik[ord], converged = prof$converged[ord],
    min_alpha_pl = prof$min_alpha_pl[ord], n_ge_C = prof$n_ge_C[ord]
  )
  fit$c_profile_type <- "exact"
  fit
}
