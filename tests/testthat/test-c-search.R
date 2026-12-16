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
  expect_identical(evinf_control(c_search = "profile")$c_search, "profile")
  expect_error(evinf_control(c_search = "grid"))
  expect_error(evinf_control(c_profile_n = 2), "at least 3")
  expect_error(evinf_control(c_profile_window = 0), "positive integer")
  # A control object saved before c_search existed keeps the ascent.
  old <- unclass(evinf_control())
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
  data(genevzinb2, package = "evinf", envir = environment())
  f <- .rehome_default_formula(y ~ x1 + x2 + x3)
  for (fp in list(NULL, ~1)) {
    if (!is.null(fp)) environment(fp) <- globalenv()
    m_def <- suppressMessages(suppressWarnings(evzinb(
      f, formula_pareto = fp, data = genevzinb2, bootstrap = FALSE, verbose = FALSE
    )))
    m_pro <- suppressMessages(suppressWarnings(evzinb(
      f, formula_pareto = fp, data = genevzinb2, bootstrap = FALSE, verbose = FALSE,
      control = evinf_control(c_search = "profile")
    )))
    full <- evinf:::c_profile_full(m_def)
    best <- full[which.max(full$loglik), ]
    expect_equal(best$C, 170)
    expect_equal(m_pro$coef$C, best$C)
    expect_gt(m_pro$log.lik, best$loglik - 0.05)
    # The ascent stays inside the data-driven c.lim, which excludes 170.
    expect_lt(m_def$log.lik, best$loglik - 2)
    # The data-driven range is widened under "profile", and the widened
    # range is what the fit records.
    expect_lt(m_pro$control$c.lim[1], m_def$control$c.lim[1])
    expect_true(isTRUE(m_pro$c_lim_default))

    # The stored profile is the exact one and agrees with c_profile_full() at
    # its maximiser.
    cp <- c_profile(m_pro)
    expect_identical(attr(cp, "type"), "exact")
    expect_named(cp, c("c", "loglik", "converged", "min_alpha_pl", "n_ge_C"))
    expect_equal(cp$c[which.max(cp$loglik)], best$C)
    expect_equal(max(cp$loglik), best$loglik, tolerance = 0.05 / abs(best$loglik))
    full_at <- evinf:::c_profile_full(m_pro, candidates = cp$c)
    expect_equal(full_at$C[which.max(full_at$loglik)], cp$c[which.max(cp$loglik)])
  }
})

test_that("c_search = \"profile\" reaches the exact-profile maximum on the bench data (round13d B1)", {
  skip_on_cran()
  bench <- evinf_bench_data(n = 5000, seed = 1)
  f <- .rehome_default_formula(y ~ x1 + x2 + x3)
  # 125 candidates in the widened range, and no "more than 100 values"
  # warning: under "profile" the range's size is the package's choice.
  expect_no_warning(
    m_pro <- suppressMessages(evzinb(f, data = bench, bootstrap = FALSE, verbose = FALSE,
                                     control = evinf_control(c_search = "profile")))
  )
  # The same with that range passed explicitly, as lr_test() refits do.
  expect_no_warning(suppressMessages(evzinb(
    f, data = bench, bootstrap = FALSE, verbose = FALSE,
    control = evinf_control(c_search = "profile", c.lim = m_pro$control$c.lim)
  )))
  # Global maximiser of c_profile_full() on these data: C = 50, log-likelihood
  # -11073.87 from the default fit's estimates (dev/round13d/a2_profiles.R).
  expect_equal(m_pro$coef$C, 50)
  expect_gt(m_pro$log.lik, -11073.87 - 0.05)
})

test_that("c_search = \"profile\" reaches the exact-profile maximum on hks (round13d B1)", {
  # About 2 minutes sequentially: run locally (NOT_CRAN=true), not on CI.
  skip_on_cran()
  skip_on_ci()
  data(hks, package = "evinf", envir = environment())
  f <- osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp
  environment(f) <- globalenv()
  fp <- ~ log1p(troopLag)
  environment(fp) <- globalenv()
  m_pro <- suppressMessages(evzinb(f, formula_pareto = fp, data = hks, bootstrap = FALSE,
                                   verbose = FALSE,
                                   control = evinf_control(c_search = "profile")))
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
  ctrl <- .fast_control(c_search = "profile", c_profile_window = 2)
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

test_that("the profile search warm-starts its coarse grid from an ascent fit, twice (round13e A1)", {
  data(genevzinb2, package = "evinf", envir = environment())
  calls <- list()
  real <- evinf:::evinf_fit_at_c_item
  local_mocked_bindings(
    evinf_fit_at_c_item = function(item, ...) {
      out <- real(item, ...)
      calls[[length(calls) + 1L]] <<- list(C = item$C, ini = item$ini, loglik = out$loglik)
      out
    },
    .package = "evinf"
  )
  ctrl <- evinf_control(c_search = "profile", c.lim = c(30, 263), init.C = 200,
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
  # The second pass: every other coarse point, from the best first-pass fit.
  ll1 <- vapply(first, `[[`, numeric(1), "loglik")
  second <- calls[length(coarse) + seq_len(length(coarse) - 1L)]
  expect_equal(vapply(second, `[[`, numeric(1), "C"), coarse[-which.max(ll1)])
  # The stored profile keeps the better of the two fits at each coarse C.
  cp <- c_profile(m)
  for (k in seq_along(coarse)) {
    both <- vapply(Filter(function(f) f$C == coarse[k], calls[seq_len(2L * length(coarse) - 1L)]),
                   `[[`, numeric(1), "loglik")
    expect_equal(cp$loglik[cp$c == coarse[k]], max(both))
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
  ctrl <- evinf_control(c_search = "profile", c.lim = c(30, 263), init.C = 200,
                        c_profile_n = 4L, c_profile_refine = 1L)
  m <- fit_evzinb_fast(bootstrap = FALSE, control = ctrl)
  y <- m$data$y
  cand <- sort(unique(y[y >= 30 & y <= 263]))
  coarse <- evinf:::evinf_coarse_c_grid(cand, 4L)
  refine <- calls[-seq_len(2L * length(coarse) - 1L)]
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

test_that("fixed-C fits inside the search use a tolerance ten times tighter (round13e A3)", {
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
  ctrl <- .fast_control(c_search = "profile", c_profile_window = 1L, max.diff.par = 0.02)
  m <- fit_evzinb_fast(control = ctrl, n_bootstraps = 2)
  expect_gt(length(tol_in), 0L)
  expect_true(all(tol_in == 0.002))
  # The ascent warm start, the final fits and the replicates' final fits keep
  # max.diff.par itself.
  expect_true(all(tol_final == 0.02))
  expect_identical(m$control$max.diff.par, 0.02)
})
