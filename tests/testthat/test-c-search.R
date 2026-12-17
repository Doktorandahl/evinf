# Round 13d: the exact C_EV profile and evinf_control(c_search = "profile").

test_that("c_profile_full() returns the exact profile over the candidates (round13d A1)", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  cand <- c(153, 170, m$coef$C)
  prof <- evinf:::c_profile_full(m, candidates = cand)
  expect_named(prof, c("C", "loglik", "converged", "min_alpha_pl", "n_ge_C"))
  expect_equal(prof$C, sort(unique(cand)))
  expect_equal(prof$n_ge_C, vapply(prof$C, function(C) sum(m$data$y >= C), integer(1)))
  # Warm-started from the fit's own estimates, the EM at the fitted C_EV can
  # only climb from the fit's log-likelihood.
  expect_gte(prof$loglik[prof$C == m$coef$C], m$log.lik - 1e-3)
  # The default candidates include the fit's own c.lim grid.
  def <- evinf:::evinf_profile_candidates(m$data$y, m$control$c.lim)
  expect_true(m$coef$C %in% def)
  expect_true(all(evinf:::evinf_wide_c_candidates(m$data$y) %in% def))
})

# ---- B1: c_search = "profile" ----------------------------------------------

test_that("evinf_control() validates c_search and its settings (round13d B1)", {
  expect_identical(evinf::evinf_control()$c_search, "profile")
  expect_identical(evinf::evinf_control(c_search = "ascent")$c_search, "ascent")
  expect_identical(.ascent_control(c_search = "profile")$c_search, "profile")
  expect_error(.ascent_control(c_search = "grid"))
  expect_error(.ascent_control(c_profile_n = 2), "at least 3")
  expect_error(.ascent_control(c_profile_window = 0), "positive integer")
  # A control object saved before c_search existed keeps the ascent.
  old <- unclass(.ascent_control())
  old$c_search <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$c_search, "ascent")
})

test_that("c_search = \"ascent\" is the unchanged default fit (round13d B1)", {
  m0 <- fit_evzinb_fast(bootstrap = FALSE)
  m1 <- fit_evzinb_fast(bootstrap = FALSE, control = .fast_control(c_search = "ascent"))
  m0$control <- m1$control <- NULL
  m0$call <- m1$call <- NULL
  expect_identical(m1, m0)
  expect_null(m0$c_profile_type)
  expect_identical(attr(c_profile(m1), "type"), "conditional")
})

test_that("c_search = \"profile\" reaches the exact-profile maximum on genevzinb2 (round13d B1)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  f <- .rehome_default_formula(y ~ x1 + x2 + x3)
  for (fp in list(NULL, ~1)) {
    if (!is.null(fp)) environment(fp) <- globalenv()
    # round13e: the pre-13e default (the ascent over the legacy c.lim)
    # against the new default (the profile search over the new c.lim).
    m_def <- suppressMessages(suppressWarnings(evzinb(
      f, formula_pareto = fp, data = genevzinb2, bootstrap = FALSE, verbose = FALSE,
      control = .legacy_control(f, genevzinb2)
    )))
    m_pro <- suppressMessages(suppressWarnings(evzinb(
      f, formula_pareto = fp, data = genevzinb2, bootstrap = FALSE, verbose = FALSE
    )))
    full <- evinf:::c_profile_full(m_def)
    best <- full[which.max(full$loglik), ]
    expect_equal(best$C, 170)
    expect_equal(m_pro$coef$C, best$C)
    expect_gt(m_pro$log.lik, best$loglik - 0.05)
    # The ascent stays inside the legacy c.lim, which excludes 170.
    expect_lt(m_def$log.lik, best$loglik - 2)
    # The new data-driven range is wider, and is what the fit records.
    expect_lt(m_pro$control$c.lim[1], m_def$control$c.lim[1])
    expect_true(isTRUE(m_pro$c_lim_default))

    # The stored profile is the exact one and agrees with c_profile_full() at
    # its maximiser.
    cp <- c_profile(m_pro)
    expect_identical(attr(cp, "type"), "exact")
    expect_named(cp, c("c", "loglik", "converged", "min_alpha_pl", "n_ge_C", "capped", "abandoned"))
    expect_equal(cp$c[which.max(cp$loglik)], best$C)
    expect_equal(max(cp$loglik), best$loglik, tolerance = 0.05 / abs(best$loglik))
    full_at <- evinf:::c_profile_full(m_pro, candidates = cp$c)
    expect_equal(full_at$C[which.max(full_at$loglik)], cp$c[which.max(cp$loglik)])
  }
})

test_that("c_search = \"profile\" reaches the exact-profile maximum on the bench data (round13d B1)", {
  # Several seconds even after round 13f's speed-ups: run locally
  # (NOT_CRAN=true) on 4 workers, not on CI.
  skip_on_cran()
  skip_on_ci()
  skip_if(parallel::detectCores() < 4L)
  old_plan <- future::plan(future::multisession, workers = 4L)
  on.exit(future::plan(old_plan), add = TRUE)
  bench <- evinf_bench_data(n = 5000, seed = 1)
  f <- .rehome_default_formula(y ~ x1 + x2 + x3)
  # The default fit.
  expect_no_warning(
    m_pro <- suppressMessages(evzinb(f, data = bench, bootstrap = FALSE, verbose = FALSE))
  )
  # No "more than 100 values" warning with a wide range passed explicitly
  # (125 candidates), as lr_test() refits of a round 13d fit do: under
  # "profile" the range's size is the package's choice.
  expect_no_warning(suppressMessages(evzinb(
    f, data = bench, bootstrap = FALSE, verbose = FALSE,
    control = .ascent_control(c_search = "profile", c.lim = c(4, 484))
  )))
  # Global maximiser of c_profile_full() on these data: C = 50, log-likelihood
  # -11073.87 from the default fit's estimates (dev/round13d/a2_profiles.R).
  expect_equal(m_pro$coef$C, 50)
  expect_gt(m_pro$log.lik, -11073.87 - 0.05)
})

test_that("c_search = \"profile\" reaches the exact-profile maximum on hks (round13d B1)", {
  # About 30 s sequentially after round 13f's speed-ups: run locally
  # (NOT_CRAN=true) on 4 workers, not on CI.
  skip_on_cran()
  skip_on_ci()
  skip_if(parallel::detectCores() < 4L)
  old_plan <- future::plan(future::multisession, workers = 4L)
  on.exit(future::plan(old_plan), add = TRUE)
  data(hks, package = "evinf", envir = environment())
  f <- osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp
  environment(f) <- globalenv()
  fp <- ~ log1p(troopLag)
  environment(fp) <- globalenv()
  m_pro <- suppressMessages(evzinb(f, formula_pareto = fp, data = hks, bootstrap = FALSE,
                                   verbose = FALSE,
                                   control = .ascent_control(c_search = "profile")))
  # Global maximiser of c_profile_full() on hks: C = 195, log-likelihood
  # -5574.75 (dev/round13d/a2_profiles.R); the default fit has C = 209,
  # -5579.68, and c.lim = [209, 8586].
  expect_equal(m_pro$coef$C, 195)
  expect_gt(m_pro$log.lik, -5574.75 - 0.05)
})

test_that("bootstrap replicates under \"profile\" search a local window (round13d B1)", {
  n_eval <- 0L
  real <- evinf:::evinf_fit_at_c
  local_mocked_bindings(
    evinf_fit_at_c = function(...) {
      n_eval <<- n_eval + 1L
      real(...)
    },
    .package = "evinf"
  )
  ctrl <- .fast_control(c_search = "profile", c_profile_window = 2,
                        c_boot_search = "window")
  fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  n_full <- n_eval
  n_eval <- 0L
  m <- fit_evzinb_fast(control = ctrl, n_bootstraps = 3)
  # Beyond the full-sample search, each replicate profiles at most 2 * 2 + 1
  # candidates around the full-sample C_EV. (The runtime estimate runs
  # min(4, n_bootstraps) replicates once more.)
  expect_lte(n_eval - n_full, 2L * 3L * (2L * 2L + 1L))
  expect_length(m$bootstraps, 3L)
  for (b in m$bootstraps) {
    expect_null(b$c_profile)
    expect_null(b$c_profile_type)
    expect_true(is.finite(b$log.lik))
  }
})

test_that("evinb() supports c_search = \"profile\" (round13d B1)", {
  m <- fit_evinb_fast(bootstrap = FALSE, control = .fast_control(c_search = "profile"))
  cp <- c_profile(m)
  expect_identical(attr(cp, "type"), "exact")
  expect_gte(m$log.lik, max(cp$loglik) - 0.05)
})

# ---- Round 13e A1: warm starts in the full-sample profile search ------------

test_that("the profile search warm-starts its coarse grid from an ascent fit, then near the best again (round13e A1, round13f A4)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  calls <- list()
  real <- evinf:::evinf_fit_at_c_item
  local_mocked_bindings(
    evinf_fit_at_c_item = function(item, ...) {
      out <- real(item, ...)
      calls[[length(calls) + 1L]] <<- list(C = item$C, ini = item$ini, loglik = out$loglik,
                                           par = out$par)
      out
    },
    .package = "evinf"
  )
  ctrl <- .ascent_control(c_search = "profile", c.lim = c(30, 263), init.C = 200,
                        c_profile_n = 6L)
  m <- fit_evzinb_fast(bootstrap = FALSE, control = ctrl)
  # The ascent fit the coarse grid starts from (the same em_fit() call).
  ini <- list(Beta.multinom.ZC = rep(0, 4), Beta.multinom.PL = rep(0, 4),
              Beta.NB = rep(0, 4), Alpha.NB = 0.01, Beta.PL = rep(0, 4), C = 200)
  asc <- NULL
  utils::capture.output(asc <- suppressWarnings(evinf:::em_fit(
    m$data$y, evinf:::evinf_object_xobj(m), ini, ctrl, full_sample = FALSE
  )))
  y <- m$data$y
  cand <- sort(unique(y[y >= 30 & y <= 263]))
  coarse <- evinf:::evinf_coarse_c_grid(cand, 6L)
  first <- calls[seq_along(coarse)]
  expect_equal(vapply(first, `[[`, numeric(1), "C"), coarse)
  for (f in first) {
    expect_equal(as.numeric(f$ini$Beta.PL), as.numeric(asc$par.mat$Beta.PL))
    expect_equal(as.numeric(f$ini$Beta.NB), as.numeric(asc$par.mat$Beta.NB))
  }
  # The second pass, from the best first-pass fit: the coarse points within
  # 5 log-likelihood units of the best and their neighbours (round13f A4).
  ll1 <- vapply(first, `[[`, numeric(1), "loglik")
  near <- which(ll1 >= max(ll1) - 5)
  redo <- setdiff(intersect(sort(unique(c(near - 1L, near, near + 1L))), seq_along(coarse)),
                  which.max(ll1))
  expect_lt(length(redo), length(coarse) - 1L)
  second <- calls[length(coarse) + seq_along(redo)]
  expect_equal(vapply(second, `[[`, numeric(1), "C"), coarse[redo])
  for (f in second) {
    expect_equal(as.numeric(f$ini$Beta.PL),
                 as.numeric(first[[which.max(ll1)]]$par$Beta.PL))
  }
  # The stored profile keeps the better of the two fits at each coarse C
  # (or, for the best three candidates, their tighter re-fit, round13f A1).
  cp <- c_profile(m)
  polished <- vapply(utils::tail(calls, 3L), `[[`, numeric(1), "C")
  for (k in seq_along(coarse)) {
    both <- vapply(Filter(function(f) f$C == coarse[k], calls[seq_len(length(coarse) + length(redo))]),
                   `[[`, numeric(1), "loglik")
    if (coarse[k] %in% polished) {
      expect_gte(cp$loglik[cp$c == coarse[k]], max(both))
    } else {
      expect_equal(cp$loglik[cp$c == coarse[k]], max(both))
    }
  }
  # The search never ends below the ascent.
  expect_gte(m$log.lik, asc$log.lik - 1e-6)
})

test_that("refinement runs as a continuation inside each interval (round13e A2)", {
  calls <- list()
  real <- evinf:::evinf_fit_at_c
  local_mocked_bindings(
    evinf_fit_at_c = function(C, y, x.obj, ini.val, ...) {
      out <- real(C, y, x.obj, ini.val, ...)
      calls[[length(calls) + 1L]] <<- list(C = C, ini = ini.val$Beta.PL, par = out$par$Beta.PL)
      out
    },
    .package = "evinf"
  )
  ctrl <- .ascent_control(c_search = "profile", c.lim = c(30, 263), init.C = 200,
                        c_profile_n = 4L, c_profile_refine = 5L)
  m <- fit_evzinb_fast(bootstrap = FALSE, control = ctrl)
  y <- m$data$y
  cand <- sort(unique(y[y >= 30 & y <= 263]))
  coarse <- evinf:::evinf_coarse_c_grid(cand, 4L)
  # Leave out the coarse passes, the fit at the ascent's own C_EV (always
  # made since round13j A2) and the 3 tighter re-fits (round13f A1).
  refine <- utils::head(calls[-seq_len(2L * length(coarse) - 1L)], -4L)
  refine <- Filter(function(f) !(f$C %in% coarse), refine)
  expect_gt(length(refine), 2L)
  # Within an interval, each candidate after the first starts from the fit
  # before it, and the candidates run monotonically in C.
  iv <- vapply(refine, function(f) max(which(coarse < f$C)), integer(1))
  n_chained <- 0L
  for (i in seq_along(refine)[-1]) {
    if (iv[i] == iv[i - 1L]) {
      expect_equal(as.numeric(refine[[i]]$ini), as.numeric(refine[[i - 1L]]$par))
      n_chained <- n_chained + 1L
    }
  }
  expect_gt(n_chained, 0L)
})

test_that("search fits use max.diff.par and only the best 3 are re-fitted tighter (round13f A1)", {
  tol_in <- numeric(0)
  tol_final <- numeric(0)
  real_at <- evinf:::evinf_fit_at_c
  real_em <- evinf:::em_fit
  local_mocked_bindings(
    evinf_fit_at_c = function(C, y, x.obj, ini.val, control, ...) {
      tol_in <<- c(tol_in, control$max.diff.par)
      real_at(C, y, x.obj, ini.val, control, ...)
    },
    em_fit = function(y, x.obj, ini.val, control, ...) {
      tol_final <<- c(tol_final, control$max.diff.par)
      real_em(y, x.obj, ini.val, control, ...)
    },
    .package = "evinf"
  )
  ctrl <- .fast_control(c_search = "profile", c_profile_n = 5L, max.diff.par = 0.02)
  m <- fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  # Every search fit at max.diff.par; then exactly the best 3 at a tenth of it.
  expect_gt(length(tol_in), 3L)
  expect_identical(sum(tol_in == 0.002), 3L)
  expect_true(all(utils::head(tol_in, -3L) == 0.02))
  expect_true(all(utils::tail(tol_in, 3L) == 0.002))
  # The ascent warm start and the final fit keep max.diff.par itself.
  expect_true(all(tol_final == 0.02))
  expect_identical(m$control$max.diff.par, 0.02)
  # The selected C_EV is the best of the re-fitted three.
  cp <- c_profile(m)
  expect_equal(m$coef$C, cp$c[which.max(cp$loglik)])
})

test_that("the second coarse pass covers the points within 5 units of the best and their neighbours (round13f A4)", {
  ll <- c(-100, -30, -12, -10, -14, -16, -40, -11)
  expect_equal(evinf:::evinf_second_pass_points(ll), c(2, 3, 4, 5, 6, 7, 8))
  expect_equal(evinf:::evinf_second_pass_points(c(-1, -50, -60, -70)), c(1, 2))
  expect_equal(evinf:::evinf_second_pass_points(c(-50, -60, -1)), c(2, 3))
  expect_equal(evinf:::evinf_second_pass_points(c(-Inf, -3, -Inf)), 1:3)
})

test_that("the refinement fits the best candidates of the conditional-profile screens (round13f A5)", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  y <- m$data$y
  xo <- evinf:::evinf_object_xobj(m)
  cand <- sort(unique(y[y >= 30 & y <= 263]))
  par <- evinf:::evinf_object_ini_val(m)
  ll <- evinf:::em_profile_c(y, xo, par, cand)$profile$loglik
  expect_equal(evinf:::evinf_profile_screen(y, xo, list(par, NULL), cand, evinf::evinf_family()),
               sort(cand[order(ll, decreasing = TRUE)[1:5]]))

  screened <- NULL
  fitted_C <- numeric(0)
  real_screen <- evinf:::evinf_profile_screen
  real_at <- evinf:::evinf_fit_at_c
  local_mocked_bindings(
    evinf_profile_screen = function(...) {
      screened <<- real_screen(...)
      screened
    },
    evinf_fit_at_c = function(C, ...) {
      fitted_C <<- c(fitted_C, C)
      real_at(C, ...)
    },
    .package = "evinf"
  )
  ctrl <- .ascent_control(c_search = "profile", c.lim = c(20, 263), init.C = 200, c_profile_n = 5L)
  m <- fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  coarse <- evinf:::evinf_coarse_c_grid(sort(unique(y[y >= 20 & y <= 263])), 5L)
  expect_gt(length(screened), 0L)
  expect_lte(length(screened), 10L)
  # Off the coarse grid, the search fits only screened candidates (and the
  # ascent's own C_EV).
  off <- setdiff(unique(fitted_C), coarse)
  expect_true(all(off %in% c(screened, m$c_profile$c)))
  expect_true(all(setdiff(screened, coarse) %in% fitted_C))
  expect_lte(length(setdiff(off, screened)), 1L)
})

test_that("evinf_profile_polish() keeps the best of the re-fits (round13f A1)", {
  fits <- lapply(1:5, function(i) list(C = i, loglik = c(-10, -3, -1, -2, -NaN)[i],
                                       par = list(Beta.PL = i, Props = 1)))
  seen <- NULL
  out <- evinf:::evinf_profile_polish(fits, function(items) {
    seen <<- vapply(items, `[[`, numeric(1), "C")
    lapply(items, function(it) list(C = it$C, loglik = c(0, -2.5, -0.5, -1.5, 0)[it$C],
                                     par = list(Beta.PL = 0)))
  })
  expect_equal(seen, c(3, 4, 2))
  expect_equal(vapply(out, `[[`, numeric(1), "loglik"), c(-10, -2.5, -0.5, -1.5, NaN))
})

test_that("search fits stop at c_profile_maxit; capped fits near the top are continued (round13f A2)", {
  expect_identical(evinf::evinf_control()$c_profile_maxit, 100L)
  expect_error(.ascent_control(c_profile_maxit = 0), "positive integer")
  old <- unclass(.ascent_control())
  old$c_profile_maxit <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$c_profile_maxit, 100L)

  steps <- integer(0)
  steps_final <- integer(0)
  real_at <- evinf:::evinf_fit_at_c
  real_em <- evinf:::em_fit
  local_mocked_bindings(
    evinf_fit_at_c = function(C, y, x.obj, ini.val, control, ...) {
      steps <<- c(steps, control$max.no.em.steps)
      real_at(C, y, x.obj, ini.val, control, ...)
    },
    em_fit = function(y, x.obj, ini.val, control, ...) {
      steps_final <<- c(steps_final, control$max.no.em.steps)
      real_em(y, x.obj, ini.val, control, ...)
    },
    .package = "evinf"
  )
  ctrl <- .fast_control(c_search = "profile", c_profile_n = 5L, c_profile_maxit = 4L,
                        max.diff.par = 1e-4)
  m <- fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  # The search fits at the cap; the continued and re-fitted ones, the ascent
  # warm start and the final fit at max.no.em.steps.
  expect_gt(sum(steps == 4L), 5L)
  expect_true(all(steps %in% c(4L, 500L)))
  expect_true(all(steps_final == 500L))
  cp <- c_profile(m)
  expect_true("capped" %in% names(cp))
  expect_true(any(cp$capped))
  # A capped point is one that did not converge, and none is left within one
  # log-likelihood unit of the best.
  expect_false(any(cp$capped & cp$converged))
  expect_false(any(cp$capped & cp$loglik >= max(cp$loglik) - 1))
  expect_equal(m$coef$C, cp$c[which.max(cp$loglik)])
})

test_that("evinf_profile_continue() continues only capped fits within one unit of the best (round13f A2)", {
  ctrl <- list(max.no.em.steps = 500L)
  mk <- function(C, ll, conv, maxit) list(C = C, loglik = ll, converged = conv, maxit = maxit,
                                         par = list(Beta.PL = C, Props = 1))
  fits <- list(mk(1, -10, TRUE, 100L), mk(2, -10.5, FALSE, 100L), mk(3, -12, FALSE, 100L),
               mk(4, -10.9, FALSE, 500L))
  seen <- NULL
  out <- evinf:::evinf_profile_continue(fits, ctrl, function(items) {
    seen <<- vapply(items, `[[`, numeric(1), "C")
    lapply(items, function(it) mk(it$C, -9, TRUE, 500L))
  })
  expect_equal(seen, 2)
  expect_equal(vapply(out, `[[`, numeric(1), "loglik"), c(-10, -9, -12, -10.9))
})

test_that("evinf_abandon_fit() stops a fit far below the best that has stalled (round13f A3)", {
  ab <- list(ref = -100, delta = 10, after = 20L)
  flat <- c(seq(-200, -150, length.out = 15), -150 + cumsum(rep(0.01, 10)))
  # Too early: fewer than 20 steps.
  expect_false(evinf:::evinf_abandon_fit(flat[1:19], ab))
  # 20+ steps, ~50 below the best, the last 5 steps gained 0.05 < 0.5.
  expect_true(evinf:::evinf_abandon_fit(flat, ab))
  # Still climbing fast enough: 5 steps gained 1 > 1% of the gap.
  climbing <- c(flat[1:20], flat[20] + 1:5 * 0.2)
  expect_false(evinf:::evinf_abandon_fit(climbing, ab))
  # Within delta of the best: never.
  near <- -105 + cumsum(rep(1e-4, 25))
  expect_false(evinf:::evinf_abandon_fit(near, ab))
  expect_false(evinf:::evinf_abandon_fit(c(flat[1:24], NaN), ab))
})

test_that("search fits far below the previous stage's best are abandoned and flagged (round13f A3)", {
  expect_identical(evinf::evinf_control()$c_profile_abandon, 10)
  expect_error(.ascent_control(c_profile_abandon = 0), "positive number")
  expect_identical(.ascent_control(c_profile_abandon = Inf)$c_profile_abandon, Inf)
  refs <- list()
  real_at <- evinf:::evinf_fit_at_c
  local_mocked_bindings(
    evinf_fit_at_c = function(C, y, x.obj, ini.val, control, fixed_zc, family, abandon = NULL) {
      refs[[length(refs) + 1L]] <<- abandon
      real_at(C, y, x.obj, ini.val, control, fixed_zc, family, abandon = abandon)
    },
    .package = "evinf"
  )
  # A small threshold, and fits that would run long (a tight tolerance).
  ctrl <- .ascent_control(c_search = "profile", c_profile_n = 6L, c.lim = c(20, 263), init.C = 200,
                        max.diff.par = 1e-5, c_profile_abandon = 0.5)
  m <- fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  cp <- c_profile(m)
  expect_true(any(cp$abandoned))
  # An abandoned point is not converged and not capped, and lies more than
  # c_profile_abandon below the best.
  expect_false(any(cp$abandoned & (cp$converged | cp$capped)))
  expect_true(all(cp$loglik[cp$abandoned] < max(cp$loglik) - 0.5))
  expect_equal(m$coef$C, cp$c[which.max(cp$loglik)])
  # Every abandonment rule refers to a stage's previous best.
  used <- Filter(Negate(is.null), refs)
  expect_gt(length(used), 0L)
  expect_true(all(vapply(used, `[[`, numeric(1), "delta") == 0.5))
  expect_true(all(vapply(used, `[[`, numeric(1), "ref") <= max(cp$loglik) + 1e-8))
  # Inf turns it off.
  m0 <- fit_evzinb_fast(control = .ascent_control(c_search = "profile", c_profile_n = 6L, init.C = 200,
                                                c.lim = c(20, 263), c_profile_abandon = Inf),
                        bootstrap = FALSE)
  expect_false(any(c_profile(m0)$abandoned))
})

# ---- Round 13e B2: the data-driven c.lim ----------------------------------

test_that("evinf_c_lim_default() runs from the median positive count to below the 10th-largest (round13e B2)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  y <- genevzinb2$y
  cl <- evinf::evinf_c_lim_default(y)
  expect_equal(cl, c(30, 173))
  pos <- y[y > 0]
  expect_equal(cl[1], min(unique(y)[unique(y) >= stats::median(pos)]))
  expect_equal(sum(y > cl[2]), 10L)
  # The pre-13e rule, kept as evinf_c_lim_legacy().
  expect_equal(evinf::evinf_c_lim_legacy(y), c(173, 263))
  # Too few distinct values above the median: the legacy rule.
  tiny <- c(0, 0, 1, 2, 3, 5)
  expect_equal(evinf::evinf_c_lim_default(tiny), evinf::evinf_c_lim_legacy(tiny))
})

test_that("the default fit uses evinf_c_lim_default() (round13e B2)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  expect_message(
    m <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE,
                control = .ascent_control(c_search = "ascent")),
    "\\[30, 173\\]"
  )
  expect_equal(m$control$c.lim, c(30, 173))
  expect_true(isTRUE(m$c_lim_default))
})

test_that("the legacy recipe reproduces the pre-13e default fit (round13e B2)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  m <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE,
              control = evinf::evinf_control(
                c_search = "ascent", c.lim = evinf::evinf_c_lim_legacy(genevzinb2$y),
                max.diff.par = 0.01, scaled_every = 0, pdf.pl.type = "approx"))
  # The C_EV and starting C_EV evinf at round 13d (main, e298d23) gave with
  # the default control. Its log-likelihood was -254.033894491577; round13j
  # A1 (the line search along each block's whole step) moved it to the value
  # below, so the recipe reproduces the old range and search, not the old
  # fit bit-for-bit.
  expect_identical(m$coef$C, 184)
  expect_identical(m$control$init.C, 207)
  expect_equal(m$log.lik, -254.03068384486497, tolerance = 1e-10)
  expect_lt(abs(m$log.lik - (-254.033894491577)), 0.01)
})

# ---- Round 13e B3: bootstrap replicates under "profile" ---------------------

test_that("evinf_control() takes c_boot_search and a numeric window (round13e B3, round13f B2)", {
  ctl <- evinf::evinf_control()
  expect_identical(ctl$c_profile_window, 3L)
  expect_error(evinf::evinf_control(c_boot_search = "grid"))
  # round13f B2: the "auto" window and its settings are gone.
  expect_error(evinf::evinf_control(c_profile_window = "auto"), "positive integer")
  expect_null(ctl$c_window_delta)
  expect_null(ctl$c_window_max)
  expect_false(any(c("c_window_delta", "c_window_max") %in% names(formals(evinf::evinf_control))))
  expect_error(evinf::evinf_control(c_window_delta = 3), "unused argument")
})

test_that("a \"window\" replicate stays inside its window around the full-sample C_EV (round13e B3)", {
  ctrl <- .ascent_control(c_search = "profile", c.lim = c(30, 263), init.C = 200,
                          c_boot_search = "window")
  m <- fit_evzinb_fast(control = ctrl, n_bootstraps = 4)
  for (b in m$bootstraps) {
    w <- b$c_window
    expect_length(w, 2L)
    y_b <- m$data$y[b$boot_id]
    cand <- sort(unique(y_b[y_b >= 30 & y_b <= 263]))
    centre <- which.min(abs(cand - m$coef$C))
    expect_equal(w, cand[c(max(1L, centre - 3L), min(length(cand), centre + 3L))])
    expect_gte(b$coef$C, w[1])
    expect_lte(b$coef$C, w[2])
  }
})

test_that("c_boot_search = \"ascent\" runs no fixed-C fits in the replicates (round13e B3)", {
  n_eval <- 0L
  real <- evinf:::evinf_fit_at_c
  local_mocked_bindings(
    evinf_fit_at_c = function(...) {
      n_eval <<- n_eval + 1L
      real(...)
    },
    .package = "evinf"
  )
  ctrl <- .fast_control(c_search = "profile", c_boot_search = "ascent")
  fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  n_full <- n_eval
  n_eval <- 0L
  m <- fit_evzinb_fast(control = ctrl, n_bootstraps = 3)
  expect_identical(n_eval, n_full)
  for (b in m$bootstraps) expect_null(b$c_window)
})

test_that("replicates run the ascent from the full-sample C_EV over the full c.lim by default (round13f B1)", {
  expect_identical(evinf::evinf_control()$c_boot_search, "ascent")
  # A control saved before c_boot_search existed keeps the window.
  old <- unclass(evinf::evinf_control())
  old$c_boot_search <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$c_boot_search, "window")
  n_eval <- 0L
  starts <- list()
  real_at <- evinf:::evinf_fit_at_c
  real_em <- evinf:::em_fit
  local_mocked_bindings(
    evinf_fit_at_c = function(...) {
      n_eval <<- n_eval + 1L
      real_at(...)
    },
    em_fit = function(y, x.obj, ini.val, control, model, full_sample = TRUE, ...) {
      if (!full_sample) starts[[length(starts) + 1L]] <<- list(C = ini.val$C, c.lim = control$c.lim)
      real_em(y, x.obj, ini.val, control, model = model, full_sample = full_sample, ...)
    },
    .package = "evinf"
  )
  ctrl <- .ascent_control(c_search = "profile", c.lim = c(30, 263), init.C = 200, c_profile_n = 5L)
  m0 <- fit_evzinb_fast(control = ctrl, bootstrap = FALSE)
  n_full <- n_eval
  n_eval <- 0L
  starts <- list()
  m <- fit_evzinb_fast(control = ctrl, n_bootstraps = 3)
  expect_identical(m$control$c_boot_search, "ascent")
  # The replicates run no fixed-C fits ...
  expect_identical(n_eval, n_full)
  for (b in m$bootstraps) expect_null(b$c_window)
  # ... and each starts at the full-sample C_EV, searching the whole c.lim.
  boot_starts <- utils::tail(starts, 3L)
  for (st in boot_starts) {
    expect_equal(st$C, m$coef$C)
    expect_equal(st$c.lim, c(30, 263))
  }
})

# ---- Round 13e B4: n_starts > 1 under "profile" ------------------------------

test_that("perturbed starts under \"profile\" jitter the coefficients at the profile's C_EV (round13e B4)", {
  seen_C <- numeric(0)
  real_em <- evinf:::em_fit
  local_mocked_bindings(
    # The ascent's starts draw C_EV from the grid; under "profile" they must not.
    evinf_jitter_ini_val = function(...) stop("an ascent-style start was drawn"),
    em_fit = function(y, x.obj, ini.val, control, ...) {
      seen_C <<- c(seen_C, ini.val$C)
      real_em(y, x.obj, ini.val, control, ...)
    },
    .package = "evinf"
  )
  ctrl <- .ascent_control(c_search = "profile", c.lim = c(30, 263), init.C = 200,
                          n_starts = 3L)
  m <- fit_evzinb_fast(bootstrap = FALSE, control = ctrl, start_seed = 1L)
  expect_equal(nrow(m$starts), 3L)
  # em_fit() runs: the profile search's ascent warm start, its final fit, and
  # one per perturbed start, each from the C_EV the profile search chose.
  expect_length(seen_C, 4L)
  expect_equal(seen_C[3:4], rep(m$starts$C[1], 2L))
  expect_equal(m$log.lik, max(m$starts$loglik))
  # The stored profile is the default start's.
  expect_identical(attr(c_profile(m), "type"), "exact")
})
