# Estimation internals: multiple random starts (round10 G.1, audit §5.10).
# See R/em_fit.R for the map of how the em_*.R files fit together.

# em_fit(), always with its own console chatter captured -- run_evzinb()/
# run_evinb() already do this for verbose = FALSE; the multi-start path below
# always suppresses it (n_starts interleaved EM traces are unreadable), and
# `verbose` there instead controls evinf_pmap()'s progress bar.
# round13d B1: search = TRUE goes through em_fit_search(), which is em_fit()
# itself unless control$c_search = "profile".
evinf_em_fit_silent <- function(y, x.obj, ini.val, control, model, family,
                                search = TRUE, announce = NULL) {
  out <- NULL
  utils::capture.output(
    out <- if (search) {
      em_fit_search(y, x.obj, ini.val, control, model = model, family = family,
                    announce = announce)
    } else {
      em_fit(y, x.obj, ini.val, control, model = model, family = family)
    }
  )
  out
}

# The one message a verbose full-sample fit under c_search = "profile" gives
# before it starts (round13e B5): the number of candidates and about how many
# fixed-C_EV fits the search will run, with a hint to set a parallel plan
# when a long search would run sequentially. round13h C1: it is given once
# the search has timed its ascent and so knows how it will run: on the plan's
# workers, or in this process (`sequential`) because the ascent took
# `t_ascent` s, too little for each fit to be worth sending to a worker
# (round13g C1). Until 13h it was given before the search and always named
# the plan's workers.
evinf_profile_message <- function(y, control, sequential = FALSE,
                                  t_ascent = NA_real_) {
  cand <- suppressWarnings(em_c_candidates(y, control$c.lim, control$prune.c.range))
  n <- length(cand)
  n_coarse <- min(n, control$c_profile_n)
  # The coarse grid, about 5 of it again near the best (round13f A4), the
  # screened candidates off the grid (up to c_profile_refine from each of
  # two screens, round13f A5), the ascent's own C_EV when it can lie off the
  # coarse grid, and the 3 tighter re-fits at the top (round13f A1).
  n_second <- min(n_coarse - 1L, 5L)
  n_refine <- min(n - n_coarse, 2L * control$c_profile_refine)
  n_fits <- n_coarse + n_second + n_refine + as.integer(n > n_coarse) +
    min(n, evinf_polish_n)
  workers <- future::nbrOfWorkers()
  where <- if (isTRUE(sequential) && workers > 1L) {
    paste0(
      "in this process, not on the plan's ", workers, " workers: the ascent ",
      "took ", evinf_format_secs_fine(t_ascent), ", so each fit is too quick ",
      "to be worth sending to a worker (see c_profile_parallel_min in ",
      "?evinf_control)."
    )
  } else {
    paste0("on ", workers, " worker", if (workers != 1L) "s", ".")
  }
  message(
    "evinf: profiling C_EV over ", n, " candidates in [", control$c.lim[1], ", ",
    control$c.lim[2], "]: about ", n_fits, " fixed-C_EV fits, ", where,
    if (workers == 1L && n_fits > 30L) {
      paste0("\nevinf: set future::plan(future::multisession) to run them in ",
             "parallel.")
    }
  )
}

# Perturb one starting point (round10 G.1): each component's coefficients
# jittered by N(0, start_jitter^2); C_EV drawn uniformly from the candidate
# grid instead of jittered, since it must stay one of the discrete candidates.
evinf_jitter_ini_val <- function(ini.val, start_jitter, c_candidates) {
  jit <- function(v) v + stats::rnorm(length(v), mean = 0, sd = start_jitter)
  ini.val$Beta.multinom.ZC <- jit(ini.val$Beta.multinom.ZC)
  ini.val$Beta.multinom.PL <- jit(ini.val$Beta.multinom.PL)
  ini.val$Beta.NB <- jit(ini.val$Beta.NB)
  ini.val$Beta.PL <- jit(ini.val$Beta.PL)
  ini.val$C <- sample(c_candidates, 1L)
  # round14 C4: an ev = "gpd" fit's scale block is jittered too (drawn last,
  # so the other blocks' draws are those of an ev = "pareto" fit). A start
  # below kappa_floor is raised to it by em_fit_fixed_c().
  if (!is.null(ini.val$Beta.Scale)) {
    ini.val$Beta.Scale <- jit(ini.val$Beta.Scale)
  }
  ini.val
}

#' Run em_fit() from one or more starting points and keep the best (round10 G.1)
#'
#' With \code{control$n_starts <= 1} (the default), this is a single,
#' unperturbed call to \code{\link{em_fit}} -- bit-identical to before
#' \code{n_starts} existed. With \code{control$n_starts > 1}, the default
#' start (\code{ini.val} as given) plus \code{control$n_starts - 1} perturbed
#' starts (\code{Beta.*} jittered by \code{N(0, start_jitter^2)}, \code{C}
#' drawn uniformly from the candidate grid) each run through
#' \code{em_fit()}, in parallel via \code{\link{evinf_pmap}} seeded from
#' \code{start_seed}, and the replicate with the highest final
#' log-likelihood is kept.
#'
#' @param y,x.obj,ini.val,control,model,family As for \code{\link{em_fit}}.
#' @param verbose Controls \code{evinf_pmap()}'s progress bar for the
#'   multi-start pass (each start's own EM console output is always
#'   suppressed there, regardless of \code{verbose} -- see
#'   \code{evinf_em_fit_silent()}). For \code{n_starts <= 1}, controls the
#'   single \code{em_fit()} call's own output, exactly as before.
#' @param start_seed Integer seed for the perturbed starts; drawn if
#'   \code{NULL} and \code{n_starts > 1}.
#'
#' @return A list with \code{best} (the winning \code{em_fit()} return
#'   list), \code{starts} (a tibble with one row per start --
#'   \code{start}, \code{loglik}, \code{C}, \code{converged},
#'   \code{n_em_steps}, and list-columns \code{loglik_trace}/\code{c_trace};
#'   \code{NULL} when \code{n_starts <= 1}, to keep single-start objects
#'   small) and \code{start_seed} (\code{NULL} when \code{n_starts <= 1}).
#' @keywords internal
evinf_run_starts <- function(y, x.obj, ini.val, control, model, family,
                             verbose = FALSE, start_seed = NULL) {
  n_starts <- control$n_starts %||% 1L
  announce <- if (verbose && identical(control$c_search, "profile")) {
    function(sequential, t_ascent) {
      evinf_profile_message(y, control, sequential, t_ascent)
    }
  }

  if (n_starts <= 1L) {
    best <- if (verbose) {
      em_fit_search(y, x.obj, ini.val, control, model = model, family = family,
                    announce = announce)
    } else {
      evinf_em_fit_silent(y, x.obj, ini.val, control, model, family)
    }
    return(list(best = best, starts = NULL, start_seed = NULL))
  }

  if (is.null(start_seed)) {
    start_seed <- sample.int(.Machine$integer.max, 1L)
  }
  # round13e B4: under c_search = "profile" the default start runs the
  # profile search, and each perturbed start jitters its coefficients at the
  # C_EV it chose (not a random C_EV, as under the ascent), then runs the
  # same final fit. object$starts thus holds one kind of fit.
  if (identical(control$c_search, "profile")) {
    return(evinf_run_starts_profile(y, x.obj, ini.val, control, model, family,
                                    verbose, start_seed, n_starts, announce))
  }
  # audit0.10-style: the candidate grid is recomputed inside em_fit() anyway;
  # suppress its ">100 values" warning here so it fires (at most) once, from
  # the actual fit, not once per start on top of that.
  c_candidates <- suppressWarnings(
    em_c_candidates(y, control$c.lim, control$prune.c.range)
  )

  fits <- evinf_pmap(
    seq_len(n_starts),
    evinf_run_one_start,
    ini.val = ini.val, y = y, x.obj = x.obj, control = control, model = model,
    family = family, start_jitter = control$start_jitter %||% 0.5,
    c_candidates = c_candidates,
    seed = start_seed, label = "start", verbose = verbose,
    chunk_size = control$chunk_size
  )

  evinf_starts_result(fits, start_seed)
}

# The best of a list of starts, and the object$starts tibble.
evinf_starts_result <- function(fits, start_seed) {
  n_starts <- length(fits)
  logliks <- vapply(fits, function(f) f$log.lik, numeric(1))
  best_idx <- which.max(logliks)

  starts <- tibble::tibble(
    start = seq_len(n_starts),
    loglik = logliks,
    C = vapply(fits, function(f) f$par.mat$C, numeric(1)),
    converged = vapply(fits, function(f) isTRUE(f$converge), logical(1)),
    n_em_steps = vapply(fits, function(f) length(f$log.lik.vec.all), integer(1)),
    loglik_trace = lapply(fits, function(f) f$log.lik.vec.all),
    c_trace = lapply(fits, function(f) f$c_trace)
  )

  list(best = fits[[best_idx]], starts = starts, start_seed = start_seed)
}

# One EM start, as mapped by evinf_pmap() in evinf_run_starts() (round13b
# B2): top level so the mapped function encloses nothing but the evinf
# namespace, with everything it needs arriving through `...`. Start 1 uses
# `ini.val` as given; later starts jitter it, drawing from the start's own
# furrr-seeded RNG stream.
evinf_run_one_start <- function(i, ini.val, y, x.obj, control, model, family,
                                start_jitter, c_candidates) {
  iv <- if (i == 1L) {
    ini.val
  } else {
    evinf_jitter_ini_val(ini.val, start_jitter, c_candidates)
  }
  fit <- evinf_em_fit_silent(y, x.obj, iv, control, model, family,
                             search = FALSE)
  fit$start_ini_C <- iv$C
  fit
}

# n_starts > 1 under c_search = "profile" (round13e B4): the default start's
# profile search, then n_starts - 1 starts with its coefficients jittered by
# N(0, start_jitter^2) at its C_EV, each running em_fit() (the final fit of
# the profile search) in parallel.
evinf_run_starts_profile <- function(y, x.obj, ini.val, control, model, family,
                                     verbose, start_seed, n_starts,
                                     announce = NULL) {
  first <- evinf_em_fit_silent(y, x.obj, ini.val, control, model, family,
                               announce = announce)
  first$start_ini_C <- first$par.mat$C
  base <- evinf_par_as_ini(first$par.mat)
  rest <- evinf_pmap(
    seq_len(n_starts - 1L),
    evinf_run_one_profile_start,
    base = base, y = y, x.obj = x.obj, control = control, model = model,
    family = family, start_jitter = control$start_jitter %||% 0.5,
    seed = start_seed, label = "start", verbose = verbose,
    chunk_size = control$chunk_size
  )
  res <- evinf_starts_result(c(list(first), rest), start_seed)
  # Whichever start wins, the exact profile is the default start's.
  res$best$c_profile <- first$c_profile
  res$best$c_profile_type <- first$c_profile_type
  res
}

# One perturbed start under c_search = "profile" (round13e B4): the
# coefficients jittered at the profile's C_EV, then em_fit(). Top level, as
# evinf_run_one_start().
evinf_run_one_profile_start <- function(i, base, y, x.obj, control, model,
                                        family, start_jitter) {
  jit <- function(v) v + stats::rnorm(length(v), mean = 0, sd = start_jitter)
  iv <- base
  iv$Beta.multinom.ZC <- jit(iv$Beta.multinom.ZC)
  iv$Beta.multinom.PL <- jit(iv$Beta.multinom.PL)
  iv$Beta.NB <- jit(iv$Beta.NB)
  iv$Beta.PL <- jit(iv$Beta.PL)
  # round14 C4: as in evinf_jitter_ini_val().
  if (!is.null(iv$Beta.Scale)) {
    iv$Beta.Scale <- jit(iv$Beta.Scale)
  }
  fit <- evinf_muffle_many_c(
    evinf_em_fit_silent(y, x.obj, iv, control, model, family, search = FALSE)
  )
  fit$start_ini_C <- iv$C
  fit
}
