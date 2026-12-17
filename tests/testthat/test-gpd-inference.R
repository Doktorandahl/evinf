# round15 Part F: inference and the ecosystem for an evinf_family(ev = "gpd")
# fit.

# The profile search by default (control = .fast_control() for the faster
# ascent): lr_test()'s refits are warm-started from the full fit, and an
# ascent from there can stop at another C_EV than a fit from the default
# start, which would make the comparisons below about the search, not the
# test.
gpd_inf_fit <- function(f = y ~ x1, ..., formula_scale = ~ x2, bootstrap = FALSE,
                        fn = evinf::evzinb, data = NULL, ev = "gpd",
                        control = evinf_control(c.lim = c(50, 1000))) {
  data <- data %||% evinf_fixture_data("genevzinb2")
  suppressWarnings(suppressMessages(fn(
    .rehome_default_formula(f), data = data, family = evinf_family(ev = ev),
    formula_scale = if (ev == "gpd") formula_scale, bootstrap = bootstrap,
    n_bootstraps = 4, boot_seed = 1, multicore = FALSE,
    control = control, ...
  )))
}

test_that("lr_test() restricts formula_scale variables (round15 F1)", {
  m <- gpd_inf_fit()   # x2 enters only the scale
  lr <- suppressMessages(lr_test(m, "x2"))
  expect_equal(lr$df, 1)
  m0 <- gpd_inf_fit(formula_scale = ~ 1)
  expect_equal(lr$loglik_restricted, m0$log.lik, tolerance = 1e-6)
  expect_gte(lr$statistic, -1e-8)
  # A variable in several components, the scale among them.
  m2 <- gpd_inf_fit(y ~ x1 + x2, formula_scale = ~ x1)
  fd <- evinf:::formula_var_remover(m2$formulas, "x1", m2$data$data)
  expect_identical(fd$df, 5L)  # nb, zi, evi, pareto, scale
  expect_identical(attr(stats::terms(fd$formulas$scale), "term.labels"), character(0))
  # An offset in the scale formula survives the restriction.
  fo <- evinf:::formula_var_remover(list(formula_nb = y ~ x1, formula_scale = ~ x2 + offset(x3)),
                                    "x2", evinf_fixture_data("genevzinb2"))
  expect_identical(deparse(fo$formulas$scale), "~1 + offset(x3)")
  # Pareto fits: the restricted formulas carry no scale entry.
  p <- gpd_inf_fit(ev = "pareto")
  expect_null(evinf:::formula_var_remover(p$formulas, "x1", p$data$data)$formulas$scale)
})

test_that("lr_test(restrict = 'pure_pareto') tests kappa = C_EV (round15 F1)", {
  m <- gpd_inf_fit(formula_scale = ~ x1 + x2)
  pp <- lr_test(m, restrict = "pure_pareto")
  expect_named(pp, c("vars", "loglik_full", "loglik_restricted", "df", "statistic",
                     "prob", "gpd_refit"))
  expect_identical(pp$vars, "pure_pareto")
  expect_equal(pp$df, 3)  # ncol of the scale design
  expect_false(pp$gpd_refit)
  expect_identical(pp$loglik_full, m$log.lik)
  p <- gpd_inf_fit(ev = "pareto")
  expect_equal(pp$loglik_restricted, p$log.lik, tolerance = 1e-6)
  expect_gte(pp$statistic, 0)
  # With vars as well: one row each.
  both <- suppressMessages(lr_test(m, "x2", restrict = "pure_pareto"))
  expect_identical(both$vars, c("x2", "pure_pareto"))
  # Weights travel to the Pareto refit.
  g2 <- evinf_fixture_data("genevzinb2")
  g2$w <- rep(c(1, 2), length.out = nrow(g2))
  mw <- gpd_inf_fit(data = g2, weights = "w")
  pw <- gpd_inf_fit(data = g2, weights = "w", ev = "pareto")
  # (the weighted log-likelihood is ~ -405, the unweighted ~ -260; the
  # warm-started refit can end at a slightly better optimum than a fit from
  # the default start)
  llw <- lr_test(mw, restrict = "pure_pareto")$loglik_restricted
  expect_lt(abs(llw - pw$log.lik), 2)
  expect_gt(abs(llw - p$log.lik), 50)
  # A Pareto fit has nothing to restrict.
  expect_error(lr_test(p, restrict = "pure_pareto"), "ev = \"gpd\"")
  expect_error(lr_test(m), "give `vars`")
})

test_that("lr_test(restrict = 'pure_pareto') never reports a negative statistic (round15 F1)", {
  for (fn in list(evinf::evzinb, evinf::evinb)) {
    m <- gpd_inf_fit(fn = fn)
    # A constructed local optimum: the gpd fit's log-likelihood below the
    # Pareto's.
    bad <- m
    bad$log.lik <- m$log.lik - 50
    expect_message(pp <- suppressWarnings(lr_test(bad, restrict = "pure_pareto")),
                   "refitted at the Pareto fit's C_EV")
    expect_true(pp$gpd_refit)
    expect_gte(pp$statistic, 0)
    expect_gte(pp$loglik_full, pp$loglik_restricted)
    # The refit is the gpd model at the Pareto C_EV from the Pareto optimum
    # with Beta.Scale = 0, so it cannot fall below the Pareto.
    expect_lt(pp$loglik_full, m$log.lik + 1e-6)
  }
})

test_that("lr_test(restrict = 'pure_pareto', bootstrap = TRUE) runs per replicate (round15 F1)", {
  m <- gpd_inf_fit(bootstrap = TRUE, control = .fast_control())
  b <- suppressWarnings(lr_test(m, restrict = "pure_pareto", bootstrap = TRUE))
  expect_named(b, c("results", "boot_results"))
  s <- b$boot_results$pure_pareto$statistic
  expect_length(s, length(evinf:::evinf_usable_bootstraps(m)))
  expect_true(all(s >= 0, na.rm = TRUE))
  expect_identical(b$results$n_bootstraps_used + b$results$n_failed_bootstraps, length(s))
  expect_true("n_gpd_refit" %in% names(b$results))
})
