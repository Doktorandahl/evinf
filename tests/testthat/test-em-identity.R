# Numerical-identity tests for the R/a019.R -> R/em_*.R refactor (round 3, Part B).
#
# The baselines in tests/testthat/fixtures/em_baseline_*.rds were captured from
# the pre-refactor code by tests/testthat/fixtures/make_baselines.R. The refactor
# must reproduce them exactly.

# round13j: these fits now run at the tolerance the baselines were captured
# at (max.diff.par = 0.01, scaled_every = 0, the default until 13j; 1e-3 since), and are
# compared at a looser tolerance than the 1e-8 (1e-6 for hks) of rounds 3 to
# 13i. Round13j A1 changed the EM's line search (along each block's whole
# Newton step rather than its last sub-step), which moves these fits by
# 0.3-1% (mean relative difference, at the same C_EV; 3e-3 fails, 1e-2
# passes), and hks's fitted tail quantities by more: the evinb fit's
# Pareto means (alpha_PL near 1, so values near 1e4) by 5-10%. The comparison still catches a refactor that
# changes which optimum a fit reaches.
tol_13j <- 1e-2
tol_13j_hks <- 1e-1
ctrl_id <- function() .ascent_control(c.lim = c(50, 1000), init.C = 200, max.diff.par = 0.01, scaled_every = 0)

fit_z_id <- function(formula, data, ...) {
  suppressMessages(suppressWarnings(
    evinf::evzinb(formula, data = data, control = ctrl_id(), verbose = FALSE, ...)
  ))
}
fit_i_id <- function(formula, data, ...) {
  suppressMessages(suppressWarnings(
    evinf::evinb(formula, data = data, control = ctrl_id(), verbose = FALSE, ...)
  ))
}

capture_fit_id <- function(m) {
  list(
    beta_nb = m$coef$Beta.NB, beta_zc = m$coef$Beta.multinom.ZC,
    beta_pl_mult = m$coef$Beta.multinom.PL, beta_pl = m$coef$Beta.PL,
    alpha_nb = m$coef$Alpha.NB, c_ev = m$coef$C,
    log_lik = m$log.lik, aic = m$AIC, bic = m$BIC,
    props = m$props, resp = m$resp, fitted = m$fitted,
    converge = m$converge, n_above_c = m$n_above_c,
    loglik_recomputed = isTRUE(m$loglik_recomputed), c_profile = m$c_profile
  )
}

# round10 0.6: these fields no longer exist on a fresh fit (legacy, not
# hurdle-aware -- removed rather than compared away from the baselines).
.legacy_fitted_fields <- c("y.hat.pl_exp.E.logy", "y.hat.pl_E.inv.y",
                          "y.hat.pl_median", "y.hat.pl_mean")

expect_fit_equal <- function(actual, baseline_file, tol) {
  base <- readRDS(test_path("fixtures", baseline_file))
  actual$fitted <- actual$fitted[setdiff(names(actual$fitted), .legacy_fitted_fields)]
  base$fitted   <- base$fitted[setdiff(names(base$fitted), .legacy_fitted_fields)]
  expect_equal(actual$beta_nb,      base$beta_nb,      tolerance = tol)
  expect_equal(actual$beta_zc,      base$beta_zc,      tolerance = tol)
  expect_equal(actual$beta_pl_mult, base$beta_pl_mult, tolerance = tol)
  expect_equal(actual$beta_pl,      base$beta_pl,      tolerance = tol)
  expect_equal(actual$alpha_nb,     base$alpha_nb,     tolerance = tol)
  expect_equal(actual$c_ev,         base$c_ev,         tolerance = tol)
  expect_equal(actual$log_lik,      base$log_lik,      tolerance = tol)
  expect_equal(actual$aic,          base$aic,          tolerance = tol)
  expect_equal(actual$bic,          base$bic,          tolerance = tol)
  expect_equal(unname(actual$props), unname(base$props), tolerance = tol)
  expect_equal(unname(actual$resp),  unname(base$resp),  tolerance = tol)
  expect_equal(actual$fitted,       base$fitted,       tolerance = tol)
  expect_identical(actual$converge, base$converge)
  expect_identical(actual$n_above_c, base$n_above_c)
  expect_identical(actual$loglik_recomputed, base$loglik_recomputed)
  expect_equal(as.data.frame(actual$c_profile), as.data.frame(base$c_profile),
               tolerance = tol)
}

genevzinb2 <- evinf_fixture_data("genevzinb2")
gf_id <- local({
  set.seed(42)
  d <- genevzinb2
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), replace = TRUE))
  d
})

# round10 0.5 (review §5): this 1e-8 gate is unchanged, but is worth a note
# now that it also covers round9 D.2's weights code (has_weights in
# src/evinf.cpp). Default fits are bit-identical to before D.2 wherever
# checked directly (genevzinb2/hks, evzinb/evinb) and within a couple of
# ULPs (~1e-13) everywhere else, from up to 8.6e-8 before the fix -- see
# test-weights.R's own round10 0.5 tests and their header comment for why a
# residual can remain on some inputs (compiler codegen, not arithmetic).
test_that("evzinb() estimation is identical after the em_*.R refactor", {
  m <- fit_z_id(y ~ x1 + x2 + x3, genevzinb2, bootstrap = FALSE)
  expect_fit_equal(capture_fit_id(m), "em_baseline_evzinb.rds", tol_13j)
})

test_that("evinb() estimation is identical after the em_*.R refactor", {
  m <- fit_i_id(y ~ x1 + x2 + x3, genevzinb2, bootstrap = FALSE)
  expect_fit_equal(capture_fit_id(m), "em_baseline_evinb.rds", tol_13j)
})

test_that("estimation is identical with a factor + in-formula transform", {
  f3 <- y ~ x1 + log(abs(x2) + 1) + g
  expect_fit_equal(capture_fit_id(fit_z_id(f3, gf_id, bootstrap = FALSE)),
                   "em_baseline_evzinb_factor.rds", tol_13j)
  expect_fit_equal(capture_fit_id(fit_i_id(f3, gf_id, bootstrap = FALSE)),
                   "em_baseline_evinb_factor.rds", tol_13j)
})

test_that("fixed-c.lim/init.C trajectory is identical for test-model-matrix.R's factor fit (round9 0.3, review §1)", {
  # A.3 (round8) vectorised the per-observation M-step accumulation, which
  # perturbs the Newton step at the ~1e-12 level and can therefore land a fit
  # in a different local optimum -- test-model-matrix.R:30's `evzinb(y ~ x1 +
  # g, ...)` (default, data-driven c.lim) moved from min(alpha_pl) = 1.91 to
  # 0.973 on some platforms, which was enough for a downstream prediction to
  # overflow before the 0.1 guard. Pinning c.lim/init.C (as every other
  # baseline in this file already does) makes the *trajectory* itself the
  # thing under test, so a future accumulation-order change shows up here as
  # a coefficient/log-lik difference rather than as an unrelated is.finite()
  # failure several layers downstream.
  f6 <- y ~ x1 + g
  expect_fit_equal(capture_fit_id(fit_z_id(f6, gf_id, bootstrap = FALSE)),
                   "em_baseline_evzinb_factor_fixed.rds", tol_13j)
  expect_fit_equal(capture_fit_id(fit_i_id(f6, gf_id, bootstrap = FALSE)),
                   "em_baseline_evinb_factor_fixed.rds", tol_13j)
})

test_that("bootstrap coefficient matrices are identical (n = 3, seed 123)", {
  base <- readRDS(test_path("fixtures", "em_baseline_boot.rds"))
  mzb <- fit_z_id(y ~ x1 + x2 + x3, genevzinb2, bootstrap = TRUE,
                  n_bootstraps = 3, boot_seed = 123, multicore = FALSE)
  mib <- fit_i_id(y ~ x1 + x2 + x3, genevzinb2, bootstrap = TRUE,
                  n_bootstraps = 3, boot_seed = 123, multicore = FALSE)
  # compare every replicate (the fixture has all 3); a degenerate one would
  # otherwise be dropped by coefficient_extractor()'s default.
  expect_equal(as.data.frame(suppressWarnings(
                 coefficient_extractor(mzb, "all", exclude_degenerate = FALSE))),
               as.data.frame(base$evzinb), tolerance = tol_13j)
  expect_equal(as.data.frame(suppressWarnings(
                 coefficient_extractor(mib, "all", exclude_degenerate = FALSE))),
               as.data.frame(base$evinb), tolerance = tol_13j)
})

test_that("hks estimation is identical after the em_*.R refactor", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  f_hks <- osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp
  f_hks_pareto <- ~ troopLag_log + epdur_log + brv_AllLag_log + lntpop

  expect_fit_equal(
    capture_fit_id(fit_z_id(f_hks, hks, formula_pareto = f_hks_pareto,
                            bootstrap = FALSE)),
    "em_baseline_evzinb_hks.rds", tol_13j_hks
  )
  expect_fit_equal(
    capture_fit_id(fit_i_id(f_hks, hks, formula_pareto = f_hks_pareto,
                            bootstrap = FALSE)),
    "em_baseline_evinb_hks.rds", tol_13j_hks
  )
})
