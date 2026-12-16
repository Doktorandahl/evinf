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
  evinf_fit_at_c(item$C, y, x.obj, item$ini, control, fixed_zc, family,
                 abandon = item$abandon)
}

# The early-abandonment rule of a search stage whose previous stage reached
# `ref` (round13f A3; NULL, never abandon, without a finite reference).
evinf_abandon_rule <- function(ref, control) {
  if (!length(ref) || !is.finite(ref) || !is.finite(control$c_profile_abandon)) {
    return(NULL)
  }
  list(ref = ref, delta = control$c_profile_abandon, after = 20L)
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
#      its two coarse neighbours (round13e A2);
#   5. the best few candidates again at a tighter tolerance (round13f A1,
#      evinf_profile_polish()).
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
  if (isTRUE(asc$c_profile_nonfinite)) {
    asc <- NULL
  }
  ini_asc <- if (is.null(asc)) ini.val else evinf_par_as_ini(asc$par.mat)

  # 2. The coarse grid from the ascent estimates. Each stage abandons fits
  # far below the best value of the stage before it (round13f A3): here the
  # ascent's.
  coarse <- evinf_coarse_c_grid(cand, control$c_profile_n)
  ab <- evinf_abandon_rule(asc$log.lik, control)
  fits <- run(lapply(coarse, function(C) list(C = C, ini = ini_asc, abandon = ab)))

  # 3. Again from the best coarse fit; keep the better fit at each C.
  best1 <- which.max(ll_of(fits))
  if (length(best1) && length(coarse) > 1L) {
    ini_b <- evinf_par_as_ini(fits[[best1]]$par)
    redo <- setdiff(seq_along(coarse), best1)
    ab <- evinf_abandon_rule(max(ll_of(fits)), control)
    fits2 <- run(lapply(coarse[redo], function(C) list(C = C, ini = ini_b, abandon = ab)))
    for (j in seq_along(redo)) {
      k <- redo[j]
      if (isTRUE(ll_of(fits2[j]) > ll_of(fits[k]))) {
        fits[[k]] <- fits2[[j]]
      }
    }
  }
  ll <- ll_of(fits)

  # 4. Refine between the coarse neighbours of the best coarse points.
  fits <- c(fits, evinf_profile_refine(
    fits, ll, coarse, cand, control,
    map_chains = function(chains) evinf_pmap(
      chains, evinf_fit_chain,
      y = y, x.obj = x.obj, control = inner, fixed_zc = fixed_zc,
      family = family, seed = 1L, label = "C_EV candidate", verbose = FALSE,
      chunk_size = 1L
    )
  ))
  # The ascent's own C_EV, unless already profiled.
  if (!is.null(asc) && !(asc$par.mat$C %in% vapply(fits, `[[`, numeric(1), "C"))) {
    fits <- c(fits, run(list(list(C = asc$par.mat$C, ini = ini_asc))))
  }
  # 5. The capped fits near the top to convergence, then the near-ties at
  # the top at the tighter tolerance.
  refit <- function(ctrl) function(items) evinf_pmap(
    items, evinf_fit_at_c_item,
    y = y, x.obj = x.obj, control = ctrl,
    fixed_zc = fixed_zc, family = family, seed = 1L, label = "C_EV candidate",
    verbose = FALSE, chunk_size = 1L
  )
  fits <- evinf_profile_continue(fits, control, refit(control))
  evinf_profile_polish(fits, refit(evinf_polish_control(control)))
}

# A search fit stopped by the c_profile_maxit cap (round13f A2): its
# log-likelihood is a lower bound on the profile there, as the EM is
# monotone.
evinf_fit_capped <- function(fit, control) {
  !isTRUE(fit$converged) && !isTRUE(fit$abandoned) &&
    isTRUE(fit$maxit < control$max.no.em.steps)
}

# Continue to convergence (max.no.em.steps, max.diff.par), each from its own
# fit, every capped search fit that ended within one log-likelihood unit of
# the best (round13f A2): its true profile value could be the maximum.
evinf_profile_continue <- function(fits, control, refit) {
  ll <- vapply(fits, `[[`, numeric(1), "loglik")
  ll[!is.finite(ll)] <- -Inf
  capped <- vapply(fits, evinf_fit_capped, logical(1), control = control)
  todo <- which(capped & ll >= max(ll) - 1)
  if (!length(todo)) {
    return(fits)
  }
  new <- refit(lapply(todo, function(k) {
    list(C = fits[[k]]$C, ini = evinf_par_as_ini(fits[[k]]$par))
  }))
  for (j in seq_along(todo)) {
    if (isTRUE(new[[j]]$loglik >= ll[todo[j]])) {
      fits[[todo[j]]] <- new[[j]]
    }
  }
  fits
}

# The number of best candidates evinf_profile_polish() re-fits.
evinf_polish_n <- 3L

# The last stage of a profile search (round13f A1): the best
# `evinf_polish_n` candidates are re-fitted at the tighter tolerance of
# evinf_polish_control(), each from its own search fit, and replace their
# search fits. The search fits stop at max.diff.par, 0.3-0.5 log-likelihood
# units short of their maximum (round 13e A3), so a near-tie between the top
# candidates could otherwise be decided by where each EM happened to stop.
# The EM is monotone, so a re-fit only raises its candidate's value. `refit`
# maps a list of list(C, ini) items to fits at that tolerance.
evinf_profile_polish <- function(fits, refit) {
  ll <- vapply(fits, `[[`, numeric(1), "loglik")
  ll[!is.finite(ll)] <- -Inf
  top <- utils::head(order(ll, decreasing = TRUE), evinf_polish_n)
  top <- top[is.finite(ll[top])]
  if (!length(top)) {
    return(fits)
  }
  new <- refit(lapply(top, function(k) {
    list(C = fits[[k]]$C, ini = evinf_par_as_ini(fits[[k]]$par))
  }))
  for (j in seq_along(top)) {
    if (isTRUE(new[[j]]$loglik >= ll[top[j]])) {
      fits[[top[j]]] <- new[[j]]
    }
  }
  fits
}

# The refinement stage of a profile search: every candidate strictly between
# the coarse neighbours of the best `c_profile_refine` coarse points, as one
# continuation chain per interval (round13e A2), run through `map_chains`
# (evinf_pmap() for the full sample, lapply() inside a bootstrap replicate).
evinf_profile_refine <- function(fits, ll, coarse, cand, control, map_chains) {
  top <- utils::head(order(ll, decreasing = TRUE), control$c_profile_refine)
  between <- numeric(0)
  for (k in top) {
    lo <- if (k > 1L) coarse[k - 1L] else coarse[k]
    hi <- if (k < length(coarse)) coarse[k + 1L] else coarse[k]
    between <- c(between, cand[cand > lo & cand < hi & !(cand %in% coarse)])
  }
  between <- sort(unique(between))
  if (!length(between)) {
    return(list())
  }
  # One chain per interval between coarse neighbours: its candidates are
  # evaluated in order away from the better neighbour, the first
  # warm-started from that neighbour's fit and each later one from the fit
  # before it.
  iv <- vapply(between, function(C) max(which(coarse < C)), integer(1))
  ab <- evinf_abandon_rule(max(ll), control)
  chains <- unname(lapply(split(between, iv), function(Cs) {
    nb <- c(max(which(coarse < Cs[1])), min(which(coarse > Cs[1])))
    list(Cs = if (ll[nb[2]] > ll[nb[1]]) rev(Cs) else Cs,
         ini = evinf_par_as_ini(fits[[nb[which.max(ll[nb])]]]$par),
         abandon = ab)
  }))
  unlist(map_chains(chains), recursive = FALSE)
}

# A chain of exact-profile points (round13e A2): `chain$Cs` in order, the
# first from `chain$ini`, each later one warm-started from the fit before it.
evinf_fit_chain <- function(chain, y, x.obj, control, fixed_zc, family) {
  ini <- chain$ini
  out <- vector("list", length(chain$Cs))
  for (i in seq_along(chain$Cs)) {
    out[[i]] <- evinf_fit_at_c(chain$Cs[i], y, x.obj, ini, control, fixed_zc, family,
                               abandon = chain$abandon)
    ini <- evinf_par_as_ini(out[[i]]$par)
  }
  out
}

# The control of the fixed-C fits inside the profile search: capped at
# c_profile_maxit EM steps (round13f A2; the final fit, the continuation of
# capped fits near the top and the polish keep max.no.em.steps). Round 13e A3
# ran them all at max.diff.par / 10, which cost 2-4x and never changed the
# selected C_EV; since round13f A1 they use max.diff.par, and only the best
# few are re-fitted at the tighter tolerance (evinf_polish_control()).
evinf_inner_control <- function(control) {
  # round13f A2: at most c_profile_maxit EM steps per search fit.
  control$max.no.em.steps <- min(control$max.no.em.steps, control$c_profile_maxit)
  control
}

# The tolerance of evinf_profile_polish()'s re-fits: ten times tighter than
# the final fit's.
evinf_polish_control <- function(control) {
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

# The candidates a bootstrap replicate profiles under c_boot_search =
# "window" (round13e B3), among the replicate's own candidates `cand`:
#   - a fixed window: the `c_profile_window` candidates either side of the
#     full-sample C_EV;
#   - "auto": every candidate within the full-sample window `boot_window`
#     (evinf_auto_c_window()), and at least the one either side of C_EV.
evinf_boot_window_candidates <- function(cand, C, control, boot_window = NULL) {
  centre <- which.min(abs(cand - C))
  w <- control$c_profile_window
  if (identical(w, "auto") && length(boot_window)) {
    rng <- range(boot_window)
    near <- cand[max(1L, centre - 1L):min(length(cand), centre + 1L)]
    return(sort(unique(c(cand[cand >= rng[1] & cand <= rng[2]], near))))
  }
  if (identical(w, "auto")) {
    w <- 1L
  }
  cand[max(1L, centre - w):min(length(cand), centre + w)]
}

# The full-sample window behind c_profile_window = "auto" (round13e B3):
# every candidate from the lowest to the highest point of the exact profile
# within `c_window_delta` of its maximum, and at least the candidate either
# side of the fitted C_EV.
evinf_auto_c_window <- function(prof_c, prof_ll, cand, C, delta) {
  ok <- is.finite(prof_ll)
  keep <- prof_c[ok & prof_ll >= max(prof_ll[ok]) - delta]
  rng <- range(c(keep, C))
  centre <- which.min(abs(cand - C))
  near <- cand[max(1L, centre - 1L):min(length(cand), centre + 1L)]
  sort(unique(c(cand[cand >= rng[1] & cand <= rng[2]], near)))
}

# The bootstrap-replicate search under c_boot_search = "window": the window
# candidates, each warm-started from the full-sample estimates. A window of
# more than `c_window_max` candidates (possible only under "auto") is searched
# coarse-then-refine instead, as in the full-sample search but sequentially
# and without the ascent and second coarse pass.
evinf_profile_search_local <- function(y, x.obj, ini.val, control, fixed_zc,
                                       family, cand, model = "evzinb",
                                       boot_window = NULL) {
  inner <- evinf_inner_control(control)
  local <- evinf_boot_window_candidates(cand, ini.val$C, control, boot_window)
  at <- function(C, ini) evinf_fit_at_c(C, y, x.obj, ini, inner, fixed_zc, family)
  if (length(local) <= control$c_window_max) {
    fits <- lapply(local, at, ini = ini.val)
  } else {
    coarse <- evinf_coarse_c_grid(local, control$c_profile_n)
    fits <- lapply(coarse, at, ini = ini.val)
    ll <- vapply(fits, `[[`, numeric(1), "loglik")
    ll[!is.finite(ll)] <- -Inf
    fits <- c(fits, evinf_profile_refine(
      fits, ll, coarse, local, control,
      map_chains = function(chains) lapply(
        chains, evinf_fit_chain, y = y, x.obj = x.obj, control = inner,
        fixed_zc = fixed_zc, family = family
      )
    ))
  }
  refit <- function(ctrl) function(items) lapply(
    items, evinf_fit_at_c_item, y = y, x.obj = x.obj,
    control = ctrl, fixed_zc = fixed_zc, family = family
  )
  fits <- evinf_profile_continue(fits, control, refit(control))
  fits <- evinf_profile_polish(fits, refit(evinf_polish_control(control)))
  attr(fits, "window") <- range(local)
  fits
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
#'   \code{converged}, \code{min_alpha_pl}, \code{n_ge_C}, \code{capped},
#'   \code{abandoned}) and
#'   \code{c_profile_type = "exact"}.
#' @keywords internal
em_fit_search <- function(y, x.obj, ini.val, control,
                          model = c("evzinb", "evinb"), full_sample = TRUE,
                          family = evinf_family(), boot_window = NULL) {
  model <- match.arg(model)
  if (!identical(control$c_search, "profile")) {
    return(em_fit(y, x.obj, ini.val, control, model = model,
                  full_sample = full_sample, family = family))
  }
  # round13e B3: c_boot_search = "ascent" -- the replicate runs the ascent
  # from the full-sample estimates, C_EV included.
  if (!full_sample && identical(control$c_boot_search, "ascent")) {
    return(evinf_muffle_many_c(
      em_fit(y, x.obj, ini.val, control, model = model,
             full_sample = FALSE, family = family)
    ))
  }
  fixed_zc <- model == "evinb"
  cand <- suppressWarnings(em_c_candidates(y, control$c.lim, control$prune.c.range))
  if (!length(cand)) {
    stop("No candidate C_EV values in c.lim.", call. = FALSE)
  }
  fits <- if (full_sample) {
    evinf_profile_search_full(y, x.obj, ini.val, control, fixed_zc, family,
                              cand, model)
  } else {
    evinf_profile_search_local(y, x.obj, ini.val, control, fixed_zc, family,
                               cand, model, boot_window)
  }
  window <- attr(fits, "window")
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
  # A replicate's final ascent stays inside its window (round13e B3), so
  # that its C_EV is the window's maximum and a C_EV on the window's edge
  # says the window was too narrow.
  final_control <- control
  if (!full_sample) {
    final_control$c.lim <- window
  }
  fit <- evinf_muffle_many_c(
    em_fit(y, x.obj, start, final_control, model = model,
           full_sample = full_sample, family = family)
  )
  fit$control <- control
  if (!full_sample) {
    fit$c_window <- window
  } else if (identical(control$c_profile_window, "auto")) {
    fit$c_boot_window <- evinf_auto_c_window(
      prof$C, prof$loglik, cand, fit$par.mat$C, control$c_window_delta
    )
  }
  ord <- order(prof$C)
  capped <- vapply(fits, evinf_fit_capped, logical(1), control = control)
  fit$c_profile <- data.frame(
    c = prof$C[ord], loglik = prof$loglik[ord], converged = prof$converged[ord],
    min_alpha_pl = prof$min_alpha_pl[ord], n_ge_C = prof$n_ge_C[ord],
    capped = capped[ord],
    abandoned = vapply(fits, function(f) isTRUE(f$abandoned), logical(1))[ord]
  )
  fit$c_profile_type <- "exact"
  fit
}
