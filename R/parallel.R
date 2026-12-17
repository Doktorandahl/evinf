# Parallel execution and progress reporting for evinf (round 5).
#
# The package runs its bootstrap / refit loops through one helper, evinf_pmap(),
# built on furrr + future. Parallelism is controlled by the user's
# future::plan(); the multicore / ncores arguments are a convenience wrapper
# (evinf_with_plan()) that sets a plan temporarily.

#' Run a function over a list in parallel, with a progress bar
#'
#' The single point through which every parallel loop in the package goes.
#' Wraps \code{furrr::future_map()} with reproducible per-element RNG streams
#' (\code{seed}) and a \pkg{progressr} progress bar that updates once per
#' element.
#'
#' @param .x A list or vector to iterate over.
#' @param .f A function applied to each element of \code{.x} (plus \code{...}).
#' @param ... Additional arguments passed on to \code{.f} on every call.
#' @param seed An integer seed. \code{furrr} derives an independent L'Ecuyer
#'   stream for each element from it, identical regardless of the number of
#'   workers or the chunk size.
#' @param label Progress-bar message.
#' @param verbose If \code{TRUE}, always show a progress bar. Otherwise one is
#'   shown only when the user has enabled a global \pkg{progressr} handler.
#' @param chunk_size Number of elements handed to a worker at a time.
#'   \code{NULL} (the default, round10 J.2, audit §5.11) picks
#'   \code{max(1, ceiling(length(.x) / (4 * future::nbrOfWorkers())))} -- four
#'   chunks per worker, balancing per-task scheduling overhead (a
#'   \code{chunk_size} of 1 when \code{length(.x)} is far larger than the
#'   worker count) against a straggler chunk leaving workers idle near the
#'   end (a \code{chunk_size} close to \code{length(.x) / nbrOfWorkers()}).
#'   This only changes how elements are grouped for dispatch, never each
#'   element's L'Ecuyer stream (verified empirically: derived from the
#'   element's position in \code{.x}, not the chunk it lands in), so results
#'   are identical across chunk sizes for the same \code{seed}.
#'
#' @param sequential If \code{TRUE}, map with \code{lapply()} in this
#'   process, whatever the plan, with no futures and no progress bar (round13g
#'   C1). Only for a \code{.f} that draws no random numbers: the per-element
#'   streams of \code{seed} are not set up.
#'
#' @return A list, the element-wise results of \code{.f}.
#' @keywords internal
evinf_pmap <- function(.x, .f, ..., seed, label = "bootstrap", verbose = FALSE,
                       chunk_size = NULL, sequential = FALSE) {
  if (!is.numeric(seed) || length(seed) != 1L) {
    stop("`seed` must be a single integer.", call. = FALSE)
  }
  if (isTRUE(sequential)) {
    return(lapply(.x, .f, ...))
  }
  if (is.null(chunk_size)) {
    chunk_size <- max(1L, ceiling(length(.x) / (4 * max(1L, future::nbrOfWorkers()))))
  }
  opts <- evinf_pmap_options(seed, chunk_size)
  run <- function(p) {
    furrr::future_map(
      .x, evinf_pmap_worker(.f, p, label), ..., .options = opts
    )
  }
  if (!evinf_progress_active(verbose)) {
    return(run(evinf_progress_noop))
  }
  res <- NULL
  progressr::with_progress({
    p <- progressr::progressor(along = .x)
    res <- run(p)
  })
  res
}

# The function evinf_pmap() hands to furrr (round13b B2): `.f` plus one
# progress tick. furrr serialises it -- with every environment it encloses --
# once per chunk, so it is built here, at top level, where its environment
# holds only these three (forced) arguments. Defined inline in evinf_pmap()
# it enclosed evinf_pmap()'s frame, and so `.x` (every bootstrap object):
# predict(confint = TRUE) with 1000 bootstraps shipped ~52 MB per chunk.
# `.f` itself must not enclose large objects either: every call site maps a
# top-level internal function and passes its inputs through `...`.
evinf_pmap_worker <- function(.f, p, label) {
  force(.f)
  force(p)
  force(label)
  function(.e, ...) {
    out <- .f(.e, ...)
    p(message = label)
    out
  }
}

# The progressor evinf_pmap() uses when no progress bar is shown; top level
# for the same reason as evinf_pmap_worker().
evinf_progress_noop <- function(...) invisible()

# furrr options for evinf_pmap() (round13b B1).
#
# globals = FALSE: furrr's default (globals = TRUE) has future scan the mapped
# function, `...` and -- per chunk -- every element of .x recursively for
# globals, in the main process, before anything is dispatched. When .x is a
# list of bootstrap model objects that scan dominates: on a real analysis
# with 1000 bootstraps a single predict(confint = TRUE) spent ~125 s scanning
# against ~4 s of computation (and 92-96% of main-process time on the
# genevzinb2 benchmark in inst/bench/bench_pmap_globals.R). Nothing a worker
# needs is found by the scan anyway: furrr always ships the mapped function
# and `...` itself, every call site passes its inputs through `...`, and the
# package's own functions come from the evinf namespace (`packages`).
evinf_pmap_options <- function(seed, chunk_size) {
  furrr::furrr_options(
    seed = as.integer(seed), chunk_size = chunk_size, packages = "evinf",
    globals = FALSE
  )
}

# Progress is shown when verbose = TRUE or the user has enabled a global
# progressr handler; otherwise the progressor is a no-op and there is no
# progress-bar overhead.
evinf_progress_active <- function(verbose) {
  if (isTRUE(verbose)) {
    return(TRUE)
  }
  isTRUE(tryCatch(progressr::handlers(global = NA), error = function(e) FALSE))
}

# One-per-session hint that setting a future::plan() is the idiomatic route.
evinf_plan_hint <- function() {
  if (isTRUE(getOption("evinf.plan_hint_shown"))) {
    return(invisible())
  }
  options(evinf.plan_hint_shown = TRUE)
  message(
    "evinf: `multicore = TRUE` sets a temporary future::plan(multisession). ",
    "For more control set the plan yourself once, e.g. ",
    "future::plan(future::multisession, workers = 8), and leave `multicore` ",
    "at its default."
  )
}

#' Evaluate an expression under a temporary \code{future::plan()}
#'
#' @param multicore \code{NULL} (default) leaves the current
#'   \code{future::plan()} untouched; \code{TRUE} sets
#'   \code{future::multisession} with \code{ncores} workers; \code{FALSE} sets
#'   \code{sequential}. The plan is always restored on exit.
#' @param ncores Number of workers for \code{multicore = TRUE}; default is one
#'   less than \code{parallelly::availableCores()}.
#' @param expr The expression to evaluate (lazily, after the plan is set).
#'
#' @return The value of \code{expr}.
#' @keywords internal
evinf_with_plan <- function(multicore = NULL, ncores = NULL, expr) {
  if (is.null(multicore)) {
    return(expr)
  }
  oplan <- future::plan()
  on.exit(future::plan(oplan), add = TRUE)
  if (isTRUE(multicore)) {
    workers <- if (is.null(ncores)) {
      max(1L, parallelly::availableCores() - 1L)
    } else {
      as.integer(ncores)
    }
    future::plan(future::multisession, workers = workers)
    evinf_plan_hint()
  } else {
    future::plan("sequential")
  }
  expr
}

# round10 J.1 (audit §5.11): project total bootstrap runtime from the first
# min(4, n_bootstraps) replicates actually completing -- superseding the old
# "runtime of the full-sample fit x n_bootstraps" proxy, which the old
# message itself flagged as "a very rough estimate" and which ignored
# parallelism entirely ("sequential" in its own text): the full-sample fit
# and a bootstrap replicate's fit time can differ substantially (e.g. a very
# different observed-response range under resampling shifts the C_EV
# candidate grid), and a multicore/ncores plan makes "runtime x
# n_bootstraps" a large overestimate.
#
# The probe replicates are positions 1..k of the *same* seed the real
# dispatch uses: furrr derives each element's L'Ecuyer stream from its
# *position* within a future_map() call. Since round13f C2 they are not
# thrown away: evinf_boot_dispatch() hands them back to the real dispatch as
# its first k elements, which it returns as they are, so the probe costs
# nothing extra and the output is bit-identical to a run without it.
#
# Emits (via message(), not cat(), so it can be suppressed with
# suppressMessages() like every other informational note in this package)
# only when verbose = TRUE or the projection exceeds 60 seconds -- a short
# bootstrap run gets no extra noise. Above evinf_long_boot_secs (10 minutes)
# the message instead lists the ways to shorten the run (round13g D1). Must be called from inside the same
# evinf_with_plan(multicore, ncores, ...) block as the real dispatch, so
# future::nbrOfWorkers() reflects the plan the real dispatch will actually
# run under. Returns the probe's replicates (NULL when there is no probe).
evinf_estimate_boot_runtime <- function(bootrun_fn, boot_spec, block2, time2,
                                        n_bootstraps, boot_seed, verbose) {
  k <- min(4L, n_bootstraps)
  if (k >= n_bootstraps) {
    return(invisible(NULL))
  }
  timed <- evinf_timed(evinf_pmap(
    seq_len(k),
    evinf_boot_one,
    runner = bootrun_fn, spec = boot_spec, blk = block2, tv = time2,
    seed = boot_seed, label = "timing probe", verbose = FALSE
  ))
  probe <- timed$value
  workers <- max(1L, future::nbrOfWorkers())
  per_rep <- evinf_probe_per_rep(timed$secs, k, workers)
  # The k probe replicates are already done (round13f C2).
  projected <- per_rep * (n_bootstraps - k) / workers

  if (projected > evinf_long_boot_secs) {
    # round13g D1: a long run gets one message with the ways to shorten it,
    # whatever `verbose` says.
    message(evinf_long_boot_message(
      projected, workers, n_bootstraps - k, per_rep, boot_spec$control,
      ascent_per_rep = evinf_ascent_probe(bootrun_fn, boot_spec, block2,
                                          time2, boot_seed)
    ))
  } else if (isTRUE(verbose) || projected > 60) {
    message(
      "evinf: projected bootstrap runtime ~", evinf_format_secs(projected),
      " (", n_bootstraps - k, " more replicates, ", workers, " worker",
      if (workers != 1L) "s" else "", "; from the first ", k,
      " replicates' observed time). This is a rough estimate -- actual ",
      "runtime depends on how each resample affects EM convergence."
    )
  }
  invisible(probe)
}

# The cost of one replicate from the probe's wall time (round13g D1): the k
# probe replicates run ceiling(k / workers) at a time, so on 4 or more
# workers the probe's wall time is about one replicate's cost. Until round
# 13g it was divided by k whatever the plan, which, with the projection's own
# division by the workers, made a parallel run's projection about
# min(k, workers) times too short.
evinf_probe_per_rep <- function(secs, k, workers) {
  secs / ceiling(k / max(1L, workers))
}

# round13g D1: the projected time of the remaining replicates above which the
# runtime probe always says how to shorten the run.
evinf_long_boot_secs <- 600

# The value of `expr` and the seconds it took (a seam for the tests).
evinf_timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- expr
  list(value = value, secs = proc.time()[["elapsed"]] - t0)
}

# The cost of one bootstrap replicate under c_boot_search = "ascent", when
# the run uses the window (round13g D1): the first replicate's resample (its
# position's RNG stream) fitted again with the ascent, and timed. NULL when
# the replicates already use the ascent. The fit is discarded.
evinf_ascent_probe <- function(bootrun_fn, boot_spec, block2, time2, boot_seed) {
  ctrl <- boot_spec$control
  if (!identical(ctrl$c_search, "profile") ||
      !identical(ctrl$c_boot_search, "window")) {
    return(NULL)
  }
  boot_spec$control$c_boot_search <- "ascent"
  evinf_timed(evinf_pmap(
    1L, evinf_boot_one,
    runner = bootrun_fn, spec = boot_spec, blk = block2, tv = time2,
    seed = boot_seed, label = "timing probe", verbose = FALSE
  ))$secs
}

# The message for a bootstrap run projected to take more than
# evinf_long_boot_secs (round13g D1): the projection, the workers, the
# replicates' C_EV search, and the alternatives. The speed-up quoted for
# c_boot_search = "ascent" is the ratio of the measured per-replicate costs.
evinf_long_boot_message <- function(projected, workers, n_more, per_rep,
                                    control, ascent_per_rep = NULL) {
  search <- if (identical(control$c_search, "profile")) {
    sprintf("c_boot_search = \"%s\"", control$c_boot_search)
  } else {
    "c_search = \"ascent\""
  }
  cores <- tryCatch(parallelly::availableCores(), error = function(e) NA)
  alts <- c(
    paste0(
      "more workers: future::plan(future::multisession, workers = n)",
      if (is.finite(cores) && cores > workers) {
        sprintf(" (%d cores available)", as.integer(cores))
      },
      "; time falls about in proportion"
    ),
    "fewer bootstraps (n_bootstraps); add_bootstraps() can add more later"
  )
  if (!is.null(ascent_per_rep) && is.finite(ascent_per_rep)) {
    ratio <- per_rep / max(ascent_per_rep, 1e-3)
    alts <- c(alts, sprintf(
      paste0("evinf_control(c_boot_search = \"ascent\"): a replicate took %s ",
             "with it here, against %s with the window (%s)"),
      evinf_format_secs_fine(ascent_per_rep), evinf_format_secs_fine(per_rep),
      if (ratio >= 1.5) sprintf("about %.0fx faster", ratio) else "no faster"
    ))
  }
  paste0(
    "evinf: the remaining ", n_more, " bootstrap replicates are projected to ",
    "take about ", evinf_format_secs(projected), " on ", workers, " worker",
    if (workers != 1L) "s", " (", evinf_format_secs_fine(per_rep),
    " per replicate; ", search, "). To shorten the run:\n",
    paste0("  * ", alts, collapse = "\n")
  )
}

# Seconds to two significant figures below a minute.
evinf_format_secs_fine <- function(s) {
  if (is.finite(s) && s < 60) {
    return(sprintf("%.2g s", s))
  }
  evinf_format_secs(s)
}

# The bootstrap dispatch of evzinb() / evinb() (round13f C2): the runtime
# probe (evinf_estimate_boot_runtime()) fits the first replicates, then the
# real dispatch maps over all n_bootstraps positions -- so every replicate
# keeps the RNG stream of its position, and so its resample -- with the
# probe's replicates in place of their positions' indices, returned as they
# are by evinf_boot_one().
evinf_boot_dispatch <- function(bootrun_fn, boot_spec, block2, time2,
                                n_bootstraps, boot_seed, verbose, chunk_size) {
  probe <- evinf_estimate_boot_runtime(
    bootrun_fn, boot_spec, block2, time2, n_bootstraps, boot_seed, verbose
  )
  x <- as.list(seq_len(n_bootstraps))
  x[seq_along(probe)] <- lapply(probe, evinf_boot_done)
  evinf_pmap(
    x,
    evinf_boot_one,
    runner = bootrun_fn, spec = boot_spec, blk = block2, tv = time2,
    seed = boot_seed, label = "bootstrap", verbose = verbose,
    chunk_size = chunk_size
  )
}

# A finished replicate, marked so evinf_boot_one() returns it as it is.
evinf_boot_done <- function(boot) {
  structure(list(boot), class = "evinf_boot_done")
}

# One bootstrap replicate, as mapped by evinf_pmap() in evzinb(), evinb(),
# add_bootstraps() and evinf_estimate_boot_runtime() (round13b B2). Top level
# so the mapped function encloses nothing but the evinf namespace; `runner`
# (bootrun_evzinb or bootrun_evinb, both namespace functions) arrives
# through `...`. `i` is the replicate's position: its RNG stream comes from
# furrr, not from `i`.
evinf_boot_one <- function(i, runner, spec, blk, tv, silent = FALSE) {
  if (inherits(i, "evinf_boot_done")) {
    return(i[[1L]])
  }
  try(runner(spec, blk, tv), silent = silent)
}

evinf_format_secs <- function(s) {
  if (!is.finite(s) || s < 60) {
    return(sprintf("%.0fs", max(s, 0)))
  }
  if (s < 3600) {
    return(sprintf("%.1f min", s / 60))
  }
  sprintf("%.1f hours", s / 3600)
}

# Flag a bootstrap replicate as degenerate -- a numerically valid fit that would
# nonetheless poison the bootstrap summaries. Checks, in order, and records the
# first matching reason (thresholds from evinf_control(): `alpha_floor`,
# `coef_limit`):
#   0. the log-likelihood was non-finite at every C_EV candidate, so em_fit()
#      kept the starting values (round13f C1), or em_fit() ended below the
#      log-likelihood of its starting values (round13i C2);
#   1. the EM did not converge (inner loop, or the C_EV profile did not settle
#      within max.c.iter -- see $c_converged to tell these apart);
#   2. a fitted linear-predictor coefficient or the NB dispersion is non-finite
#      or larger than `coef_limit` in absolute value;
#   3. the smallest fitted Pareto shape on the replicate's own resample is
#      non-finite or below `alpha_floor`.
# Sets $degenerate (a single logical) and $degenerate_reason (string or NA).
evinf_flag_degenerate <- function(boot, X.PL, control) {
  af <- control$alpha_floor %||% 0.001
  cl <- control$coef_limit %||% 50
  reason <- NA_character_

  if (isTRUE(boot$c_profile_nonfinite)) {
    # round13f C1: em_fit() kept the starting values.
    reason <- evinf_nonfinite_reason
  } else if (isTRUE(boot$ll_below_start)) {
    # round13i C2: em_fit() ended below its starting log-likelihood.
    reason <- boot$degenerate_reason
  } else if (isFALSE(boot$converge)) {
    reason <- if (isFALSE(boot$c_converged)) {
      "C_EV profile did not settle within max.c.iter"
    } else if (is.character(boot$degenerate_reason) &&
               isTRUE(startsWith(boot$degenerate_reason, "EM did not converge"))) {
      # round14 0.3: em_fit()'s own reason, which says why when it can
      # (evinf_cap_reason()).
      boot$degenerate_reason
    } else {
      "EM did not converge within max.no.em.steps"
    }
  }

  if (is.na(reason)) {
    comps <- list(
      Beta.NB          = boot$coef$Beta.NB,
      Beta.multinom.ZC = boot$coef$Beta.multinom.ZC,   # NULL for evinb
      Beta.multinom.PL = boot$coef$Beta.multinom.PL,
      Beta.PL          = boot$coef$Beta.PL,
      # round15 0.4: the scale block of an ev = "gpd" fit (NULL, skipped,
      # for ev = "pareto").
      Beta.Scale       = boot$coef$Beta.Scale,
      Alpha.NB         = boot$coef$Alpha.NB
    )
    for (nm in names(comps)) {
      v <- comps[[nm]]
      if (is.null(v)) next
      if (any(!is.finite(v))) {
        reason <- sprintf("non-finite coefficient in %s", nm)
        break
      }
      hit <- which(abs(v) > cl)
      if (length(hit)) {
        lbl <- if (!is.null(names(v))) names(v)[hit[1]] else nm
        reason <- sprintf(
          "coefficient %s = %.3g in %s exceeds coef_limit (%g)",
          lbl, v[hit[1]], nm, cl)
        break
      }
    }
  }

  if (is.na(reason)) {
    min_a <- suppressWarnings(
      min(exp(as.numeric(cbind(1, X.PL) %*% boot$coef$Beta.PL))))
    if (!is.finite(min_a)) {
      reason <- "fitted Pareto shape is not finite"
    } else if (min_a < af) {
      reason <- sprintf(
        "smallest fitted Pareto shape %.3g < alpha_floor (%.3g)", min_a, af)
    }
  }

  boot$degenerate <- !is.na(reason)
  boot$degenerate_reason <- reason
  boot
}

# Trim a fitted evzinb / evinb object to the fields bootrun_*() reads, so that
# only a compact "spec" is shipped to parallel workers (not the raw data frame,
# the c-profile, the loglik trace or the fitted-value vectors).
evinf_boot_spec <- function(full_run) {
  spec <- list()
  spec$data <- list(
    y             = full_run$data$y,
    x.nb          = full_run$data$x.nb,
    x.pl          = full_run$data$x.pl,
    x.multinom.zc = full_run$data$x.multinom.zc,
    x.multinom.pl = full_run$data$x.multinom.pl
  )
  spec$offset_nb <- full_run$offset_nb
  spec$offset_zc <- full_run$offset_zc
  spec$offset_pl_mult <- full_run$offset_pl_mult
  # round14 A2: the scale design of an ev = "gpd" fit (absent otherwise).
  spec$data$x.sc <- full_run$data$x.sc
  spec$offset_sc <- full_run$offset_sc
  spec$weights   <- full_run$weights
  spec$has_weights <- isTRUE(full_run$has_weights)  # round10 0.5
  spec$family    <- full_run$family
  spec$control   <- full_run$control
  spec$coef      <- full_run$coef
  spec$formulas  <- full_run$formulas
  spec$terms     <- full_run$terms
  spec$xlevels   <- full_run$xlevels
  spec$block_vec <- full_run$block_vec
  spec$bootstrap_scheme <- full_run$bootstrap_scheme
  spec$block_length <- full_run$block_length
  class(spec) <- class(full_run)
  spec
}

# Count the bootstrap replicates whose C_EV estimate sits on an endpoint of the
# C_EV candidate grid for the full sample (the unique observed response values
# inside control$c.lim). This is informational -- a warning, not a degeneracy
# criterion: excluding these replicates would bias the bootstrap distribution of
# C_EV inward.
evinf_c_boundary_count <- function(full_run, boots) {
  cl <- full_run$control$c.lim
  if (is.null(cl)) {
    return(0L)
  }
  uy <- sort(unique(full_run$data$y))
  grid <- uy[uy >= cl[1] & uy <= cl[2]]
  if (!length(grid)) {
    return(0L)
  }
  ends <- range(grid)
  c_boot <- vapply(boots, function(b) {
    if (inherits(b, "try-error")) NA_real_ else b$coef$C
  }, numeric(1))
  sum(c_boot %in% ends, na.rm = TRUE)
}

# Per-endpoint breakdown behind evinf_warn_c_boundary() (audit0.10 §3.3,
# F.3): which candidate-range endpoint(s) the bootstrap replicates' C_EV
# equalled, and how many times each. NULL when there is no data-driven
# candidate range to hit a boundary of (mirrors evinf_c_boundary_count()'s
# early returns).
evinf_c_boundary_detail <- function(full_run, boots) {
  cl <- full_run$control$c.lim
  if (is.null(cl)) {
    return(NULL)
  }
  uy <- sort(unique(full_run$data$y))
  grid <- uy[uy >= cl[1] & uy <= cl[2]]
  if (!length(grid)) {
    return(NULL)
  }
  ends <- range(grid)
  c_boot <- vapply(boots, function(b) {
    if (inherits(b, "try-error")) NA_real_ else b$coef$C
  }, numeric(1))
  list(
    lower = list(value = ends[1], n = sum(c_boot == ends[1], na.rm = TRUE)),
    upper = list(value = ends[2], n = sum(c_boot == ends[2], na.rm = TRUE))
  )
}

# Issue the "C_EV reached the boundary" warning, naming which endpoint(s)
# were hit and how many times (audit0.10 §3.3, F.3) -- shared by evzinb(),
# evinb() and add_bootstraps() so the message can't drift between the three
# call sites. Returns the total boundary count (invisibly), which callers
# store as object$n_c_on_boundary.
evinf_warn_c_boundary <- function(full_run, boots) {
  n_c_bnd <- evinf_c_boundary_count(full_run, boots)
  if (n_c_bnd == 0L) {
    return(invisible(n_c_bnd))
  }
  detail <- evinf_c_boundary_detail(full_run, boots)
  if (isTRUE(all.equal(detail$lower$value, detail$upper$value))) {
    msg <- sprintf("C_EV equalled the candidate boundary (%s) in %d",
                   format(detail$lower$value), n_c_bnd)
  } else {
    parts <- character(0)
    if (detail$upper$n > 0L) {
      parts <- c(parts, sprintf("the upper candidate endpoint (%s) in %d",
                                format(detail$upper$value), detail$upper$n))
    }
    if (detail$lower$n > 0L) {
      parts <- c(parts, sprintf("the lower endpoint (%s) in %d",
                                format(detail$lower$value), detail$lower$n))
    }
    msg <- paste0("C_EV equalled ", paste(parts, collapse = " and "))
  }
  warning(msg, " of ", length(boots), " bootstrap replicates; consider ",
          "widening c.lim.", call. = FALSE)
  invisible(n_c_bnd)
}
