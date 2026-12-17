# round14 Part A: the API and parameter plumbing of the generalized Pareto
# extreme-value state, evinf_family(ev = "gpd").

gpd_fit <- function(..., formula_scale = NULL, bootstrap = FALSE, data = NULL,
                    fn = evinf::evzinb) {
  data <- data %||% evinf_fixture_data("genevzinb2")
  suppressMessages(fn(
    y ~ x1 + x2 + x3, data = data, family = evinf_family(ev = "gpd"),
    formula_scale = formula_scale, bootstrap = bootstrap, n_bootstraps = 3,
    boot_seed = 1, multicore = FALSE, control = .fast_control(), ...
  ))
}

test_that("evinf_family() takes ev = 'pareto' / 'gpd' (round14 A1)", {
  expect_identical(evinf_family()$ev, "pareto")
  expect_identical(evinf_family(ev = "gpd")$ev, "gpd")
  expect_error(evinf_family(ev = "lomax"))
  expect_identical(evinf:::evinf_family_ev_code(evinf_family()), 0L)
  expect_identical(evinf:::evinf_family_ev_code(evinf_family(ev = "gpd")), 1L)
  # A family saved before 1.1.0 has no `ev` and is the Pareto model.
  old <- structure(list(count = "nbinom", zero = "mixture"), class = "evinf_family")
  expect_identical(evinf:::evinf_family_ev_code(old), 0L)
  expect_output(print(evinf_family(ev = "gpd")), "ev: +gpd")
  expect_output(print(evinf_family()), "ev: +pareto")
  # The plain-string shorthand still names the count family.
  expect_identical(evinf:::evinf_resolve_family("poisson"),
                   evinf_family(count = "poisson"))
  m <- fit_evzinb_fast(bootstrap = FALSE, family = "poisson")
  expect_identical(m$family$ev, "pareto")
  expect_identical(m$family$count, "poisson")
})

test_that("formula_scale is validated (round14 A2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  expect_error(
    suppressMessages(evzinb(y ~ x1, data = g2, formula_scale = ~ x1, bootstrap = FALSE)),
    "evinf_family\\(ev = \"gpd\"\\)"
  )
  expect_error(
    suppressMessages(evinb(y ~ x1, data = g2, formula_scale = ~ x1, bootstrap = FALSE)),
    "evinf_family\\(ev = \"gpd\"\\)"
  )
  expect_error(gpd_fit(formula_scale = "x1"), "must be NULL or a formula")
})

test_that("kappa_floor and init.Beta.Scale are validated and stored (round14 A3, A4)", {
  expect_identical(evinf_control()$kappa_floor, 0.1)
  expect_identical(evinf_control(kappa_floor = 1)$kappa_floor, 1)
  for (bad in list(0, -0.1, 1.5, NA_real_, c(0.1, 0.2), "a")) {
    expect_error(evinf_control(kappa_floor = bad), "kappa_floor")
  }
  expect_error(evinf_control(init.Beta.Scale = "a"), "init.Beta.Scale")
  expect_null(evinf_control()$init.Beta.Scale)
  # A control object saved before 1.1.0 gets the default floor.
  old <- evinf_control()
  old$kappa_floor <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$kappa_floor, 0.1)
})

test_that("a gpd fit's scale block is named, counted and reported (round14 A3)", {
  m <- gpd_fit(formula_scale = ~ x1, bootstrap = TRUE)
  cf <- coef(m)
  expect_true(all(c("scale_(Intercept)", "scale_x1") %in% names(cf)))
  # After the Pareto block, before alpha_nb and c_ev.
  expect_identical(utils::tail(names(cf), 4),
                   c("scale_(Intercept)", "scale_x1", "alpha_nb", "c_ev"))
  expect_identical(names(coef(m, component = "scale")), c("(Intercept)", "x1"))
  expect_identical(m$control$kappa_floor, 0.1)
  # npar: the ev = "pareto" count plus ncol(model.matrix(formula_scale)).
  mp <- fit_evzinb_fast(bootstrap = FALSE)
  k <- ncol(stats::model.matrix(~ x1, evinf_fixture_data("genevzinb2")))
  expect_identical(length(m$par.all), length(mp$par.all) + k)
  expect_equal(stats::AIC(m), 2 * length(m$par.all) - 2 * m$log.lik)
  expect_identical(attr(stats::logLik(m), "df"), length(mp$par.all) + k)
  # vcov() / confint() from the bootstraps and coefficient_extractor().
  expect_true(all(c("scale_(Intercept)", "scale_x1") %in% rownames(vcov(m))))
  expect_true(all(c("scale_(Intercept)", "scale_x1") %in% rownames(confint(m))))
  ce <- coefficient_extractor(m, component = "scale")
  expect_identical(names(ce), c("(Intercept)", "x1"))
  # One row per usable replicate (since round14 C1 estimates the scale, a
  # genevzinb2 replicate can drift toward the exponential-tail limit and be
  # flagged degenerate).
  expect_identical(nrow(ce), length(evinf:::evinf_usable_bootstraps(m, TRUE)))
  expect_gte(nrow(ce), 1L)
  expect_true("scale" %in% coefficient_extractor(m, component = "all")$.component)
  # Each replicate carries its own named scale block.
  expect_identical(names(m$bootstraps[[1]]$coef$Beta.Scale), c("(Intercept)", "x1"))
  # formula() / terms() know the component.
  expect_identical(all.vars(formula(m, component = "scale")), c("y", "x1"))
  expect_s3_class(terms(m, component = "scale"), "terms")
})

test_that("formula_scale defaults to ~ 1, not formula_nb (round14 A2, D3)", {
  m <- gpd_fit()
  expect_identical(names(m$coef$Beta.Scale), "(Intercept)")
  expect_identical(attr(terms(m$formulas$formula_scale), "term.labels"), character(0))
  # One-sided formulas get the count formula's response.
  expect_identical(all.vars(m$formulas$formula_scale), "y")
})

test_that("formula_scale handles factors, offsets and NA like formula_pareto (round14 A2)", {
  d <- genevzinb2_factor()
  d$pop <- exp(seq(-0.5, 0.5, length.out = nrow(d)))
  d$x4 <- d$x1
  d$x4[c(3, 7)] <- NA
  m <- gpd_fit(formula_scale = ~ g + x4 + offset(log(pop)), data = d)
  # Rows with NA in a scale-only variable are dropped from every component.
  expect_identical(nrow(m$data$data), nrow(d) - 2L)
  expect_identical(length(m$data$y), nrow(d) - 2L)
  expect_identical(nrow(m$data$x.sc), nrow(d) - 2L)
  expect_identical(m$xlevels$scale$g, c("a", "b", "c"))
  expect_identical(names(m$coef$Beta.Scale), c("(Intercept)", "gb", "gc", "x4"))
  expect_equal(m$offset_sc, log(d$pop[-c(3, 7)]))
  expect_false("offset(log(pop))" %in% colnames(m$data$x.sc))
})

test_that("evinb() takes ev = 'gpd' and formula_scale (round14 A2)", {
  m <- gpd_fit(formula_scale = ~ x2, fn = evinf::evinb)
  expect_s3_class(m, "evinb")
  expect_identical(names(m$coef$Beta.Scale), c("(Intercept)", "x2"))
  expect_identical(m$family$ev, "gpd")
  mp <- fit_evinb_fast(bootstrap = FALSE)
  expect_identical(length(m$par.all), length(mp$par.all) + 2L)
})

test_that("an ev = 'pareto' fit has no scale block at all (round14 A3)", {
  m <- fit_evzinb_fast(n_bootstraps = 2)
  expect_false("Beta.Scale" %in% names(m$coef))
  expect_false(any(grepl("^scale_", names(coef(m)))))
  for (b in m$bootstraps) expect_false("Beta.Scale" %in% names(b$coef))
  expect_false("formula_scale" %in% names(m$formulas))
  expect_false("scale" %in% names(m$terms))
  expect_false("scale" %in% names(m$xlevels))
  expect_false("x.sc" %in% names(m$data))
  expect_false("offset_sc" %in% names(m))
  expect_identical(m$family$ev, "pareto")
  expect_error(coef(m, component = "scale"), "not available here")
  expect_error(coefficient_extractor(m, component = "scale"), "not available here")
  mi <- fit_evinb_fast(bootstrap = FALSE)
  expect_false("Beta.Scale" %in% names(mi$coef))
})

test_that("downstream functions refuse a gpd fit until round 15 (round14 scope)", {
  m <- gpd_fit(bootstrap = TRUE)
  msg <- "not yet supported for ev = \"gpd\" fits \\(evinf 1.1.0 development\\)"
  calls <- list(
    predict = function() predict(m),
    fitted = function() fitted(m),
    residuals = function() residuals(m),
    simulate = function() simulate(m),
    classify_states = function() classify_states(m),
    state_table = function() state_table(m),
    evinf_pmf = function() evinf:::evinf_pmf(m, y = 0:3),
    evinf_cdf = function() evinf:::evinf_cdf(m, y = 0:3),
    marginal_effects = function() marginal_effects(m),
    lr_test = function() lr_test(m, "x1"),
    compare_models = function() compare_models(m),
    tidy = function() tidy(m),
    glance = function() glance(m),
    summary = function() summary(m),
    print = function() print(m),
    check_evinf = function() check_evinf(m),
    plot = function() plot(m),
    plot_c_profile = function() plot_c_profile(m),
    augment = function() augment(m),
    oob_evaluation = function() oob_evaluation(m),
    predict_grid = function() predict_grid(m, "x1"),
    revzinb_fit = function() revzinb_fit(m),
    update = function() update(m, bootstrap = FALSE)
  )
  for (nm in names(calls)) {
    expect_error(calls[[nm]](), msg, info = nm)
  }
  skip_if_not_installed("marginaleffects")
  expect_error(marginaleffects::get_predict(m, newdata = m$data$data), msg)
  # emmeans calls recover_data() inside try() and raises its own error, so
  # test the methods themselves (and that emmeans() fails at all).
  expect_error(evinf:::recover_data.evzinb(m), msg)
  expect_error(evinf:::emm_basis.evzinb(m), msg)
  skip_if_not_installed("emmeans")
  expect_error(suppressMessages(utils::capture.output(emmeans::emmeans(m, ~ x3),
                                                      type = "message")))
})

test_that("data stays the 5th argument of evzinb()/evinb(), as in 0.8.10 (round15 0.1, D15)", {
  g2 <- evinf_fixture_data("genevzinb2")
  fml <- .rehome_default_formula(y ~ x1 + x2)
  zi <- .rehome_default_formula(~ x1)
  ctl <- .fast_control()
  q <- function(e) suppressMessages(e)
  named <- q(evzinb(formula_nb = fml, formula_zi = zi, formula_evi = zi,
                    formula_pareto = zi, data = g2, bootstrap = FALSE, control = ctl))
  # 0.8.10's argument order: formula_nb, formula_zi, formula_evi,
  # formula_pareto, data, bootstrap.
  positional <- q(evzinb(fml, zi, zi, zi, g2, FALSE, control = ctl))
  expect_identical(coef(positional), coef(named))
  expect_identical(logLik(positional), logLik(named))
  # The 0.8.10 / 1.0.0 positions run through family; formula_scale follows it.
  args <- names(formals(evzinb))
  expect_identical(
    args[1:17],
    c("formula_nb", "formula_zi", "formula_evi", "formula_pareto", "data",
      "bootstrap", "n_bootstraps", "multicore", "ncores", "block", "weights",
      "time", "bootstrap_scheme", "block_length", "family", "formula_scale",
      "boot_seed")
  )
  named_i <- q(evinb(formula_nb = fml, formula_evi = zi, formula_pareto = zi,
                     data = g2, bootstrap = FALSE, control = ctl))
  positional_i <- q(evinb(fml, zi, zi, g2, FALSE, control = ctl))
  expect_identical(coef(positional_i), coef(named_i))
  args_i <- names(formals(evinb))
  expect_identical(args_i[which(args_i == "family") + 1L], "formula_scale")
  expect_identical(args_i[4], "data")
  # formula_scale by position, right after family.
  g <- q(evzinb(fml, zi, zi, zi, g2, FALSE, 3, NULL, NULL, NULL, NULL, NULL,
                NULL, NULL, evinf_family(ev = "gpd"), ~ x2, control = ctl))
  expect_true("scale_x2" %in% names(coef(g)))
})
