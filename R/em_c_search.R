# Estimation internals: the exact-profile search for C_EV (round13d B1).
# See R/em_fit.R for the map of how the em_*.R files fit together, and
# R/c_profile_full.R for the exact-profile building blocks.
#
#   em_fit_search()
#     control$c_search == "ascent"  -> em_fit(), unchanged
#     control$c_search == "profile" ->
#       full sample: ascent warm start, coarse grid (twice), refinement
#                    (evinf_pmap())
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

# The full-sample exact-profile search (round13e A1):
#   1. an ascent fit (em_fit()) over the same candidates, which is cheap;
#   2. the coarse grid, every point warm-started from the ascent estimates;
#   3. the coarse grid again, warm-started from the best coarse fit, keeping
#      the better of the two fits at each C (the fixed-C EM ends at different
#      maxima from different starts: round 13d, failure mode 4);
#   4. every candidate strictly between the coarse neighbours of the best
#      `c_profile_refine` coarse points, in a continuation from the better of
#      its two coarse neighbours (round13e A2).
# The ascent's own C_EV is profiled too (from the ascent estimates), so the
# search never ends below the ascent.
evinf_profile_search_full <- function(y, x.obj, ini.val, control, fixed_zc,
                                      family, cand, model = "evzinb") {
  inner <- evinf_inner_control(control)
  run <- function(items) {
    if (!length(items)) {
      return(list())
    }
    evinf_pmap(
      items, evinf_fit_at_c_item,
      y = y, x.obj = x.obj, control = inner, fixed_zc = fixed_zc,
      family = family, seed = 1L, label = "C_EV candidate", verbose = FALSE,
      chunk_size = control$chunk_size
    )
  }
  ll_of <- function(fits) {
    ll <- vapply(fits, `[[`, numeric(1), "loglik")
    ll[!is.finite(ll)] <- -Inf
    ll
  }

  # 1. The ascent fit. It can fail where the profile does not (the
  # log-likelihood NaN at every candidate after warm-up, e.g. on data with no
  # extreme tail); the coarse grid then starts from the initial values.
  asc <- tryCatch(evinf_ascent_quiet(y, x.obj, ini.val, control, model, family),
                  error = function(e) NULL)
  ini_asc <- if (is.null(asc)) ini.val else evinf_par_as_ini(asc$par.mat)

  # 2. The coarse grid from the ascent estimates.
  coarse <- evinf_coarse_c_grid(cand, control$c_profile_n)
  fits <- run(lapply(coarse, function(C) list(C = C, ini = ini_asc)))

  # 3. Again from the best coarse fit; keep the better fit at each C.
  best1 <- which.max(ll_of(fits))
  if (length(best1) && length(coarse) > 1L) {
    ini_b <- evinf_par_as_ini(fits[[best1]]$par)
    redo <- setdiff(seq_along(coarse), best1)
    fits2 <- run(lapply(coarse[redo], function(C) list(C = C, ini = ini_b)))
    for (j in seq_along(redo)) {
      k <- redo[j]
      if (isTRUE(ll_of(fits2[j]) > ll_of(fits[k]))) {
        fits[[k]] <- fits2[[j]]
      }
    }
  }
  ll <- ll_of(fits)

  # 4. Refine between the coarse neighbours of the best coarse points.
  top <- utils::head(order(ll, decreasing = TRUE), control$c_profile_refine)
  between <- numeric(0)
  for (k in top) {
    lo <- if (k > 1L) coarse[k - 1L] else coarse[k]
    hi <- if (k < length(coarse)) coarse[k + 1L] else coarse[k]
    between <- c(between, cand[cand > lo & cand < hi & !(cand %in% coarse)])
  }
  between <- sort(unique(between))
  # One chain per interval between coarse neighbours, run in parallel: its
  # candidates are evaluated in order away from the better neighbour, the
  # first warm-started from that neighbour's fit and each later one from the
  # fit before it (round13e A2).
  iv <- vapply(between, function(C) max(which(coarse < C)), integer(1))
  chains <- unname(lapply(split(between, iv), function(Cs) {
    nb <- c(max(which(coarse < Cs[1])), min(which(coarse > Cs[1])))
    list(Cs = if (ll[nb[2]] > ll[nb[1]]) rev(Cs) else Cs,
         ini = evinf_par_as_ini(fits[[nb[which.max(ll[nb])]]]$par))
  }))
  if (length(chains)) {
    fits <- c(fits, unlist(evinf_pmap(
      chains, evinf_fit_chain,
      y = y, x.obj = x.obj, control = inner, fixed_zc = fixed_zc,
      family = family, seed = 1L, label = "C_EV candidate", verbose = FALSE,
      chunk_size = 1L
    ), recursive = FALSE))
  }
  items <- list()
  # The ascent's own C_EV, unless already profiled.
  if (!is.null(asc) && !(asc$par.mat$C %in% c(coarse, between))) {
    items <- c(items, list(list(C = asc$par.mat$C, ini = ini_asc)))
  }
  c(fits, run(items))
}

# A chain of exact-profile points (round13e A2): `chain$Cs` in order, the
# first from `chain$ini`, each later one warm-started from the fit before it.
evinf_fit_chain <- function(chain, y, x.obj, control, fixed_zc, family) {
  ini <- chain$ini
  out <- vector("list", length(chain$Cs))
  for (i in seq_along(chain$Cs)) {
    out[[i]] <- evinf_fit_at_c(chain$Cs[i], y, x.obj, ini, control, fixed_zc, family)
    ini <- evinf_par_as_ini(out[[i]]$par)
  }
  out
}

# The control of the fixed-C fits inside the profile search (round13e A3): a
# tolerance ten times tighter than the final fit's, so that comparisons
# between candidates are not dominated by where each EM happened to stop (at
# max.diff.par = 0.01 fits stop 0.3-0.5 log-likelihood units short).
evinf_inner_control <- function(control) {
  control$max.diff.par <- control$max.diff.par / 10
  control
}

# em_fit() as the warm start of the profile search: console output captured,
# no full-sample warnings (it is a starting point, not the fit), and the
# ">100 candidates" advice muffled (see em_fit_search()).
evinf_ascent_quiet <- function(y, x.obj, ini.val, control, model, family) {
  out <- NULL
  utils::capture.output(
    out <- evinf_muffle_many_c(
      em_fit(y, x.obj, ini.val, control, model = model, full_sample = FALSE,
             family = family)
    )
  )
  out
}

# Muffle em_c_candidates()'s "more than 100 values" advice: it is about the
# cost of the ascent's per-iteration grid, which under c_search = "profile"
# only warm-starts and polishes the profile search.
evinf_muffle_many_c <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (grepl("c.range contains more than 100 values", conditionMessage(w),
                fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# The bootstrap-replicate search: the `c_profile_window` candidates either
# side of the full-sample C_EV (ini.val$C), each warm-started from the
# full-sample estimates, run sequentially inside the replicate.
evinf_profile_search_local <- function(y, x.obj, ini.val, control, fixed_zc,
                                       family, cand, model = "evzinb") {
  centre <- which.min(abs(cand - ini.val$C))
  w <- control$c_profile_window
  local <- cand[max(1L, centre - w):min(length(cand), centre + w)]
  lapply(local, evinf_fit_at_c, y = y, x.obj = x.obj, ini.val = ini.val,
         control = evinf_inner_control(control), fixed_zc = fixed_zc,
         family = family)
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
  fits <- search(y, x.obj, ini.val, control, fixed_zc, family, cand, model)
  prof <- evinf_profile_tibble(fits)
  best <- which.max(replace(prof$loglik, !is.finite(prof$loglik), -Inf))
  if (!length(best) || !is.finite(prof$loglik[best])) {
    stop("The log-likelihood is NaN or infinite at every profiled C_EV ",
         "candidate. Try a different c.lim.", call. = FALSE)
  }
  start <- evinf_par_as_ini(fits[[best]]$par)

  # The data-driven range is wide by design (evinf_resolve_c()), and
  # refits (lr_test(), compare_models()) inherit it as an explicit c.lim; the
  # ascent here only polishes the profile's best point (evinf_muffle_many_c()).
  fit <- evinf_muffle_many_c(
    em_fit(y, x.obj, start, control, model = model,
           full_sample = full_sample, family = family)
  )
  ord <- order(prof$C)
  fit$c_profile <- data.frame(
    c = prof$C[ord], loglik = prof$loglik[ord], converged = prof$converged[ord],
    min_alpha_pl = prof$min_alpha_pl[ord], n_ge_C = prof$n_ge_C[ord]
  )
  fit$c_profile_type <- "exact"
  fit
}
