# Estimation internals: the exact-profile search for C_EV (round13d B1).
# See R/em_fit.R for the map of how the em_*.R files fit together, and
# R/c_profile_full.R for the exact-profile building blocks.
#
#   em_fit_search()
#     control$c_search == "ascent"  -> em_fit(), unchanged
#     control$c_search == "profile" ->
#       full sample: ascent warm start, coarse grid (twice), refinement
#                    (evinf_pmap())
#       bootstrap:   the ascent from the full-sample estimates (the default,
#                    c_boot_search = "ascent"), or a local window around the
#                    full-sample C_EV (sequential)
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
#      maxima from different starts: round 13d, failure mode 4); since
#      round13f A4 only near the best (evinf_second_pass_points());
#   4. the best `c_profile_refine` candidates of two conditional-profile
#      screens (round13f A5, evinf_profile_screen()), each in a continuation
#      from the better of its two coarse neighbours (round13e A2);
#   5. the best few candidates again at a tighter tolerance (round13f A1,
#      evinf_profile_polish()).
# The ascent's own C_EV is profiled too (from the ascent estimates, keeping
# the better fit when the refinement already profiled it), so the
# search never ends below the ascent.
evinf_profile_search_full <- function(y, x.obj, ini.val, control, fixed_zc,
                                      family, cand, model = "evzinb",
                                      announce = NULL) {
  inner <- evinf_inner_control(control)
  # round13g C1: set once the ascent is timed, below.
  seq_search <- FALSE
  run <- function(items) {
    if (!length(items)) {
      return(list())
    }
    evinf_pmap(
      items, evinf_fit_at_c_item,
      y = y, x.obj = x.obj, control = inner, fixed_zc = fixed_zc,
      family = family, seed = 1L, label = "C_EV candidate", verbose = FALSE,
      chunk_size = control$chunk_size, sequential = seq_search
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
  t_asc <- proc.time()[["elapsed"]]
  asc <- tryCatch(evinf_ascent_quiet(y, x.obj, ini.val, control, model, family),
                  error = function(e) NULL)
  # round13g C1: when the ascent was quick, every fit of the search is about
  # as quick, and dispatching them to workers costs more than it saves (on
  # genevzinb2, 10 workers were slower than one): run the search in this
  # process. round13h C2: "quick" is relative to this session's per-future
  # overhead (evinf_profile_sequential()). The fits draw no random numbers,
  # so the result is identical either way.
  t_asc <- proc.time()[["elapsed"]] - t_asc
  seq_search <- evinf_profile_sequential(t_asc, control)
  # round13h C1: a verbose fit says how the search will run once that is
  # known (see evinf_profile_message()).
  if (!is.null(announce)) {
    announce(seq_search, t_asc)
  }
  if (isTRUE(asc$c_profile_nonfinite)) {
    asc <- NULL
  }
  ini_asc <- if (is.null(asc)) ini.val else evinf_par_as_ini(asc$par.mat)
  # round13j A3: an ascent from the default starting values (every
  # coefficient zero) that failed -- flagged degenerate, or not converged --
  # is a poor warm start: in a narrow c.lim on hks (c(80, 120)) it was a
  # ridge far below the maximum, and the search started from it ended at
  # C_EV = 80, -11814.5, against -6107.7 at C_EV = 98, unflagged. Restart
  # the ascent from a short GLM start instead (evinf_glm_start()), keep the
  # better of the two ascents, and, if that one failed too, start the
  # search's fits from the GLM start itself.
  search_start <- "ascent"
  if (evinf_ascent_failed(asc) && evinf_is_default_start(ini.val, model)) {
    ini_glm <- evinf_glm_start(y, x.obj, ini.val, family, model)
    asc_glm <- tryCatch(evinf_ascent_quiet(y, x.obj, ini_glm, control, model, family),
                        error = function(e) NULL)
    if (isTRUE(asc_glm$c_profile_nonfinite)) {
      asc_glm <- NULL
    }
    if (!is.null(asc_glm) &&
        (is.null(asc) || isTRUE(asc_glm$log.lik > asc$log.lik))) {
      asc <- asc_glm
    }
    search_start <- "glm"
    ini_asc <- if (evinf_ascent_failed(asc)) ini_glm else evinf_par_as_ini(asc$par.mat)
  }

  # 2. The coarse grid from the ascent estimates. Each stage abandons fits
  # far below the best value of the stage before it (round13f A3): here the
  # ascent's.
  coarse <- evinf_coarse_c_grid(cand, control$c_profile_n)
  ab <- evinf_abandon_rule(asc$log.lik, control)
  fits <- run(lapply(coarse, function(C) list(C = C, ini = ini_asc, abandon = ab)))

  # 3. Again from the best coarse fit; keep the better fit at each C. Only
  # the coarse points within 5 log-likelihood units of the best, and their
  # coarse neighbours, are fitted again (round13f A4).
  best1 <- which.max(ll_of(fits))
  if (length(best1) && length(coarse) > 1L) {
    ini_b <- evinf_par_as_ini(fits[[best1]]$par)
    redo <- setdiff(evinf_second_pass_points(ll_of(fits)), best1)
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

  # 4. Refine: the best candidates of the conditional-profile screens
  # (round13f A5), as continuations from their coarse neighbours.
  screened <- evinf_profile_screen(
    y, x.obj, list(if (!is.null(asc)) asc$par.mat, fits[[which.max(ll)]]$par),
    cand, family, control$c_profile_refine, control = control
  )
  fits <- c(fits, evinf_profile_refine(
    fits, ll, coarse, cand, control, between = screened,
    map_chains = function(chains) evinf_pmap(
      chains, evinf_fit_chain,
      y = y, x.obj = x.obj, control = inner, fixed_zc = fixed_zc,
      family = family, seed = 1L, label = "C_EV candidate", verbose = FALSE,
      chunk_size = 1L, sequential = seq_search
    )
  ))
  # The ascent's own C_EV, from the ascent's own estimates, so the search
  # never ends below the ascent. round13j A2: also when the refinement has
  # already profiled that C_EV, keeping the better of the two fits there.
  # Until 13j it was skipped then, and the refinement chain's fit, started
  # from a coarse neighbour, could end at a lower stationary point at the
  # same C_EV (Poisson sim_evzinb: -2479.196 at C_EV = 5 against the
  # ascent's -2479.058).
  if (!is.null(asc)) {
    own <- run(list(list(C = asc$par.mat$C, ini = ini_asc)))
    k <- which(vapply(fits, `[[`, numeric(1), "C") == asc$par.mat$C)
    if (!length(k)) {
      fits <- c(fits, own)
    } else if (isTRUE(ll_of(own) > ll_of(fits[k[1]]))) {
      fits[[k[1]]] <- own[[1]]
    }
  }
  # round15 0.2 (D14): the Pareto anchor of an ev = "gpd" search. The
  # Pareto model's ascent (the scale held at zero, fix_scale), then its
  # C_EV fitted exactly from its estimates with the scale free, kept in
  # the profile like the ascent's own C_EV above. The EM is monotone, so
  # the gpd search never ends below the Pareto ascent.
  pareto_profile <- NULL
  anchor_failed <- FALSE
  if (evinf_scale_shift_on(family, control)) {
    anchor <- evinf_pareto_anchor(y, x.obj, ini.val, control, model, family)
    # round15b D2: recorded on the fit (em_fit_search()).
    anchor_failed <- is.null(anchor)
    if (!is.null(anchor)) {
      pareto_profile <- anchor$profile
      own <- run(list(list(C = anchor$C, ini = anchor$ini)))
      k <- which(vapply(fits, `[[`, numeric(1), "C") == anchor$C)
      if (!length(k)) {
        fits <- c(fits, own)
      } else if (isTRUE(ll_of(own) > ll_of(fits[k[1]]))) {
        fits[[k[1]]] <- own[[1]]
      }
    }
  }
  # 5. The capped fits near the top to convergence, then the near-ties at
  # the top at the tighter tolerance.
  refit <- function(ctrl) function(items) evinf_pmap(
    items, evinf_fit_at_c_item,
    y = y, x.obj = x.obj, control = ctrl,
    fixed_zc = fixed_zc, family = family, seed = 1L, label = "C_EV candidate",
    verbose = FALSE, chunk_size = 1L, sequential = seq_search
  )
  fits <- evinf_profile_continue(fits, control, refit(control))
  fits <- evinf_profile_polish(fits, refit(evinf_polish_control(control)))
  attr(fits, "start") <- search_start
  attr(fits, "pareto_profile") <- pareto_profile
  if (anchor_failed) {
    attr(fits, "pareto_anchor_failed") <- TRUE
  }
  fits
}

# round15 0.2 (D14): the Pareto ascent that anchors an ev = "gpd" profile
# search -- em_fit() with the scale held at zero (control$fix_scale), which is
# the ev = "pareto" model. Returns its C_EV, its estimates as a start
# (Beta.Scale = 0) and its conditional profile (stored on the fit for
# plot(type = "c_profile")), or NULL if it fails.
evinf_pareto_anchor <- function(y, x.obj, ini.val, control, model, family) {
  ctl <- control
  ctl$fix_scale <- TRUE
  ini <- ini.val
  ini$Beta.Scale <- rep(0, length(ini.val$Beta.Scale))
  asc <- tryCatch(evinf_ascent_quiet(y, x.obj, ini, ctl, model, family),
                  error = function(e) NULL)
  if (is.null(asc) || isTRUE(asc$c_profile_nonfinite) || !is.finite(asc$log.lik)) {
    return(NULL)
  }
  par <- evinf_par_as_ini(asc$par.mat)
  par$Beta.Scale <- rep(0, length(ini.val$Beta.Scale))
  list(C = asc$par.mat$C, ini = par, loglik = asc$log.lik,
       profile = asc$c_profile)
}

# round15 0.2: add the final fit's own C_EV to a stored exact profile that
# does not contain it.
evinf_profile_add_point <- function(prof, fit, y) {
  ext <- em_extend_design(list(X.PL = fit$x.pl), length(y))
  row <- data.frame(
    c = fit$par.mat$C, loglik = fit$log.lik, converged = isTRUE(fit$converge),
    min_alpha_pl = min(exp(drop(ext$pl %*% fit$par.mat$Beta.PL))),
    n_ge_C = sum(y >= fit$par.mat$C), capped = FALSE, abandoned = FALSE
  )
  prof <- rbind(prof, row)
  prof[order(prof$c), , drop = FALSE]
}

# round13j A3: did the profile search's warm-start ascent fail (flagged
# degenerate by em_fit(), e.g. capped at max.no.em.steps or ending below its
# start, or not converged)?
evinf_ascent_failed <- function(asc) {
  is.null(asc) || isTRUE(asc$degenerate) || !isTRUE(asc$converge)
}

# round13j A3: are these the package's default starting values, every
# coefficient zero (evzinb() / evinb() without init.Beta.*)? Under evinb()
# the zero block is held at its own fixed value and is not checked.
evinf_is_default_start <- function(ini.val, model = "evzinb") {
  blocks <- c("Beta.multinom.PL", "Beta.NB", "Beta.PL", "Beta.Scale")
  if (!identical(model, "evinb")) blocks <- c("Beta.multinom.ZC", blocks)
  b <- unlist(ini.val[blocks])
  length(b) > 0L && all(b == 0)
}

# round13j A3: a short GLM start for the profile search when the ascent from
# the default starting values failed. The count block comes from a negative
# binomial GLM (Poisson for a Poisson count state) of y on the count design,
# with its offset and weights and at most 10 iterations, fitted to the body
# of the data: the rows below the starting C_EV and, when the model has a
# zero state (evzinb(), or a hurdle), above zero. Every other block stays at
# its start, as does C_EV. Falls back to the starting values if the GLM
# fails.
evinf_glm_start <- function(y, x.obj, ini.val, family = evinf_family(),
                            model = "evzinb") {
  ext <- em_extend_design(x.obj, length(y))
  # The body only: the count state models neither the extreme tail nor the
  # excess zeros, and a GLM fitted to every row lets its dispersion absorb
  # both (hks, c.lim = c(80, 120): alpha_nb 26, and the ascent from there
  # ends at C_EV = 100, -6110.2; on the rows below C_EV, alpha_nb 17 and the
  # same; on the positive rows below C_EV, alpha_nb 1.0 and C_EV = 98,
  # -6107.7, the maximum).
  rows <- y < ini.val$C
  if (!identical(model, "evinb") || identical(family$zero, "hurdle")) {
    rows <- rows & y > 0
  }
  if (sum(rows) <= ncol(ext$nb)) {
    return(ini.val)
  }
  X <- ext$nb[rows, , drop = FALSE]
  yy <- y[rows]; off <- ext$offset[rows]; w <- ext$weights[rows]
  ctl <- stats::glm.control(maxit = 10)
  out <- ini.val
  fit <- tryCatch(suppressWarnings(
    if (identical(family$count, "poisson")) {
      stats::glm.fit(X, yy, weights = w, offset = off, family = stats::poisson(),
                     control = ctl)
    } else {
      MASS::glm.nb(yy ~ X - 1 + offset(off), weights = w, control = ctl)
    }), error = function(e) NULL)
  b <- if (is.null(fit)) NULL else as.numeric(stats::coef(fit))
  if (length(b) == ncol(ext$nb) && all(is.finite(b))) {
    out$Beta.NB <- b
    th <- fit$theta
    if (!identical(family$count, "poisson") && length(th) == 1L &&
        is.finite(th) && th > 0) {
      out$Alpha.NB <- 1 / th
    }
  }
  out
}

# round13h C2: does the full-sample profile search run in this process?
#
# * c_profile_parallel_min a number (seconds): when the ascent took less, as
#   in round13g C1 (whose default was 0.05).
# * "auto" (the default since 13h): when the ascent took less than
#   evinf_parallel_k times the per-future overhead of the current plan,
#   measured once per session and plan (evinf_future_overhead()). The ascent
#   and the overhead both scale with the machine, so their ratio decides the
#   same way on a fast and a slow one, where an absolute threshold does not:
#   sim_evzinb's ascent (0.053 s) sat at 13g's 0.05.
# * a plan with one worker: always, without measuring.
#
# Calibration (dev/round13h, 12-core arm64 Mac, multisession, warm workers):
# the overhead is 1.1-1.5 ms per future on 2-10 workers. genevzinb2 (ascent
# 7-8 ms, <= 7 overheads) ran its search 1.5-1.6x faster in this process on
# 2 and 4 workers; sim_evzinb (ascent 53 ms, >= 36 overheads) ran it
# 1.3-2.2x faster on the workers. k = 15 lies between, with a margin of 2x
# either way.
evinf_parallel_k <- 15

evinf_profile_sequential <- function(t_ascent, control) {
  pm <- control$c_profile_parallel_min %||% "auto"
  if (is.numeric(pm)) {
    return(t_ascent < pm)
  }
  if (future::nbrOfWorkers() <= 1L) {
    return(TRUE)
  }
  overhead <- evinf_future_overhead()
  if (!is.finite(overhead)) {
    return(t_ascent < 0.05)  # the probe failed: 13g's absolute threshold
  }
  t_ascent < evinf_parallel_k * overhead
}

# Per-session cache of evinf_future_overhead(), by plan.
.evinf_session <- new.env(parent = emptyenv())

# The per-future overhead of the current plan, in seconds: measured on the
# first call for a plan (class and number of workers) and cached for the rest
# of the session. NA if the probe fails.
evinf_future_overhead <- function() {
  workers <- future::nbrOfWorkers()
  key <- paste(c(class(future::plan()), workers), collapse = "/")
  cache <- .evinf_session$future_overhead %||% list()
  if (is.null(cache[[key]])) {
    cache[[key]] <- evinf_measure_future_overhead(workers)
    .evinf_session$future_overhead <- cache
  }
  cache[[key]]
}

# One round is a trivial future per worker, with no globals and no packages,
# so a worker loads nothing: the probe takes 50-100 ms, against 0.2-0.4 s for
# a first furrr round that loads evinf on every worker. The first round is a
# warm-up; the overhead is the median of the next three, per future. The
# futures draw no random numbers and leave .Random.seed alone.
#
# round13j A4: a round is timed as at least evinf_timer_resolution (one
# tick of proc.time()): on the Windows CI runner two empty futures finished
# within one tick, the overhead came out as 0, and "auto" then never ran
# the search in this process.
evinf_measure_future_overhead <- function(workers) {
  one_round <- function() {
    fs <- lapply(seq_len(workers), function(i) {
      future::future(NULL, globals = FALSE, packages = character(),
                     seed = NULL, lazy = FALSE)
    })
    lapply(fs, future::value)
    invisible(NULL)
  }
  tryCatch({
    one_round()
    secs <- evinf_time_rounds(one_round, 3L)
    max(stats::median(secs), evinf_timer_resolution) / workers
  }, error = function(e) NA_real_)
}

# The resolution of proc.time()'s elapsed time, in seconds.
evinf_timer_resolution <- 0.001

# The elapsed time of `n` calls of `one_round()`, each timed on its own.
evinf_time_rounds <- function(one_round, n) {
  vapply(seq_len(n), function(i) {
    t0 <- proc.time()[["elapsed"]]
    one_round()
    proc.time()[["elapsed"]] - t0
  }, numeric(1))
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

# The coarse points the second coarse pass fits again (round13f A4): those
# within 5 log-likelihood units of the best first-pass fit, and each one's
# immediate coarse neighbours. Far below the best, a better fit from another
# start would not change which candidate wins.
evinf_second_pass_points <- function(ll, delta = 5) {
  near <- which(ll >= max(ll) - delta)
  k <- sort(unique(c(near - 1L, near, near + 1L)))
  k[k >= 1L & k <= length(ll)]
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

# The refinement stage of a profile search: the candidates `between` (the
# screened ones, round13f A5; until then every candidate between the coarse
# neighbours of the best coarse points), as one continuation chain per
# interval between coarse points (round13e A2), run through `map_chains`.
evinf_profile_refine <- function(fits, ll, coarse, cand, control, map_chains,
                                 between) {
  # Only candidates strictly inside the coarse range and not on the grid.
  between <- between[between > min(coarse) & between < max(coarse) &
                       !(between %in% coarse)]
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

# The candidates the refinement fits under round13f A5: the best `n`
# (c_profile_refine) candidates of each conditional profile (em_profile_c()'s
# one log_lik_profile_fun() call over every candidate, every other parameter
# held fixed), one per parameter list in `pars` (the ascent's estimates and
# the best coarse fit's; NULL entries are skipped).
#
# round15 0.2 (D14): for an ev = "gpd" fit each parameter list is screened
# twice, with kappa / C_EV held (as above) and with kappa held (the scale
# intercept shifted per candidate, evinf_profile_abs()), and the best `n` of
# each go forward.
evinf_profile_screen <- function(y, x.obj, pars, cand, family, n = 5L,
                                 control = NULL) {
  out <- numeric(0)
  top_of <- function(ll) {
    ll[!is.finite(ll)] <- -Inf
    top <- utils::head(order(ll, decreasing = TRUE), n)
    cand[top[is.finite(ll[top])]]
  }
  shift_on <- !is.null(control) && evinf_scale_shift_on(family, control)
  # round15b A1: with the scale free, the relative convention is screened at
  # the feasible start for each candidate's bounded rows (y >= C), the start
  # its fit would use (evinf_profile_rel()).
  bounded <- !is.null(control) && evinf_is_gpd(family) && !isTRUE(control$fix_scale)
  for (par in Filter(Negate(is.null), pars)) {
    prof <- em_profile_c(y, x.obj, par, cand, family = family, keep_c = par$C)
    rel_ll <- prof$profile$loglik
    if (bounded) {
      rel_ll <- evinf_profile_rel(rel_ll, y, x.obj, par, cand, family, control)$loglik
    }
    out <- c(out, top_of(rel_ll))
    if (shift_on) {
      ll_abs <- evinf_profile_abs(y, x.obj, par, cand, family, control)
      if (!is.null(ll_abs)) {
        out <- c(out, top_of(ll_abs))
      }
    }
  }
  sort(unique(out))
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
# "window" (round13e B3), among the replicate's own candidates `cand`: the
# `c_profile_window` candidates either side of the full-sample C_EV.
evinf_boot_window_candidates <- function(cand, C, control) {
  centre <- which.min(abs(cand - C))
  w <- control$c_profile_window
  cand[max(1L, centre - w):min(length(cand), centre + w)]
}

# The bootstrap-replicate search under c_boot_search = "window": the window
# candidates, each warm-started from the full-sample estimates.
evinf_profile_search_local <- function(y, x.obj, ini.val, control, fixed_zc,
                                       family, cand, model = "evzinb") {
  inner <- evinf_inner_control(control)
  local <- evinf_boot_window_candidates(cand, ini.val$C, control)
  fits <- lapply(local, function(C) {
    evinf_fit_at_c(C, y, x.obj, ini.val, inner, fixed_zc, family)
  })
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
#' With \code{control$c_search = "ascent"}, exactly
#' \code{\link{em_fit}()}. With \code{"profile"} (the default since round
#' 13e), first the exact profile
#' likelihood in \eqn{C_{EV}} is computed (the EM run to convergence at each
#' candidate): over a coarse grid plus a refinement for the full sample
#' (\code{full_sample = TRUE}), over a window around \code{ini.val$C} for a
#' bootstrap replicate. Then \code{em_fit()} runs from the best point found,
#' and its conditional \code{c_profile} is replaced by the exact one.
#'
#' @inheritParams em_fit
#' @param announce \code{NULL}, or a function of \code{(sequential,
#'   t_ascent)} that the full-sample profile search calls once it has timed
#'   its ascent and decided whether to run in this process (round13h C1;
#'   \code{evinf_run_starts()} passes one for a verbose fit).
#' @return \code{em_fit()}'s return list; under \code{"profile"} with
#'   \code{c_profile} the exact profile (columns \code{c}, \code{loglik},
#'   \code{converged}, \code{min_alpha_pl}, \code{n_ge_C}, \code{capped},
#'   \code{abandoned}) and
#'   \code{c_profile_type = "exact"}.
#' @keywords internal
em_fit_search <- function(y, x.obj, ini.val, control,
                          model = c("evzinb", "evinb"), full_sample = TRUE,
                          family = evinf_family(), announce = NULL) {
  model <- match.arg(model)
  if (!identical(control$c_search, "profile")) {
    return(em_fit(y, x.obj, ini.val, control, model = model,
                  full_sample = full_sample, family = family))
  }
  # round13e B3: c_boot_search = "ascent" (the default since round13f B1)
  # -- the replicate runs the ascent from the full-sample estimates, C_EV
  # included, over the full-sample c.lim.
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
                              cand, model, announce = announce)
  } else {
    evinf_profile_search_local(y, x.obj, ini.val, control, fixed_zc, family,
                               cand, model)
  }
  window <- attr(fits, "window")
  search_start <- attr(fits, "start")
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
  # round15 0.2: an ev = "gpd" fit's final ascent starts from the profile's
  # best point and may end higher, at that C_EV or another; the stored
  # profile records it, so that the selected C_EV is its argmax.
  if (evinf_scale_shift_on(family, control) && is.finite(fit$log.lik)) {
    k <- which(fit$c_profile$c == fit$par.mat$C)
    if (length(k)) {
      if (!isTRUE(fit$c_profile$loglik[k] >= fit$log.lik)) {
        fit$c_profile$loglik[k] <- fit$log.lik
        fit$c_profile$converged[k] <- isTRUE(fit$converge)
      }
    } else {
      fit$c_profile <- evinf_profile_add_point(fit$c_profile, fit, y)
    }
  }
  if (!is.null(attr(fits, "pareto_profile"))) {
    fit$c_profile_pareto <- attr(fits, "pareto_profile")
  }
  # round15b D2: the Pareto anchor of a gpd search failed (only then is the
  # field set); a verbose fit (`announce` given) says so.
  if (isTRUE(attr(fits, "pareto_anchor_failed"))) {
    fit$pareto_anchor_failed <- TRUE
    if (!is.null(announce)) {
      message("evinf: the Pareto anchor of the gpd C_EV search (an ev = \"pareto\" ",
              "ascent) failed, so the search ran without it and is not guaranteed ",
              "to end at or above the Pareto ascent's log-likelihood.")
    }
  }
  # round13j A3: "glm" when the search restarted from a GLM start because
  # its ascent from the default starting values failed.
  if (identical(search_start, "glm")) {
    fit$c_search_start <- "glm"
  }
  fit
}
