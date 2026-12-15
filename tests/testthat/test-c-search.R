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
  expect_identical(evinf_control()$c_search, "ascent")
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
  m <- fit_evzinb_fast(control = .fast_control(c_search = "profile", c_profile_window = 2),
                       n_bootstraps = 3)
  n_full <- nrow(c_profile(m))
  # The full sample profiles its coarse grid plus refinement; each replicate
  # at most 2 * 2 + 1 candidates around the full-sample C_EV. (The runtime
  # estimate runs min(4, n_bootstraps) replicates once more.)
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
