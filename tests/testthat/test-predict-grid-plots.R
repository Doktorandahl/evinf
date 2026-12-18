# audit 4.6 - predict_grid() and the plot methods.

test_that("predict_grid() returns a long tibble with the documented columns", {
  m <- fit_evzinb_fast(n_bootstraps = 5)

  g <- predict_grid(m, "x1", type = "harmonic", n = 12)
  expect_s3_class(g, "tbl_df")
  expect_identical(names(g),
                   c("variable", "value", "type", "estimate", "conf.low", "conf.high"))
  expect_equal(nrow(g), 12)
  expect_true(all(g$variable == "x1"))
  expect_true(all(is.finite(g$estimate)))
  expect_true(all(is.na(g$conf.low)))
})

test_that("predict_grid() holds the other covariates fixed at one value", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  # The held-fixed covariates must be constant across the grid: predictions for
  # a flat grid in x1 should trace a single smooth curve, and re-running with a
  # different `fixed` rule should move it.
  g_mean <- predict_grid(m, "x1", type = "harmonic", n = 8, fixed = "mean")
  g_med  <- predict_grid(m, "x1", type = "harmonic", n = 8, fixed = "median")
  expect_equal(nrow(g_mean), 8)
  expect_false(isTRUE(all.equal(g_mean$estimate, g_med$estimate)))

  # `at` pins a covariate explicitly.
  g_at <- predict_grid(m, "x1", type = "harmonic", n = 8, at = list(x2 = 0))
  expect_equal(nrow(g_at), 8)
})

test_that("predict_grid(type = 'states') pivots to one row per state", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  g <- predict_grid(m, "x1", type = "states", n = 6)
  expect_setequal(unique(g$type), c("pr_zero", "pr_count", "pr_evi"))
  expect_equal(nrow(g), 18)
  expect_message(predict_grid(m, "x1", type = "states", n = 4, confint = TRUE),
                 "not available")
})

test_that("predict_grid() adds bootstrap confidence intervals on request", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  g <- predict_grid(m, "x1", type = "harmonic", n = 6, confint = TRUE)
  expect_false(any(is.na(g$conf.low)))
  expect_false(any(is.na(g$conf.high)))
  expect_true(all(g$conf.low <= g$conf.high))
})

test_that("predict_grid() rejects an unknown variable", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  expect_error(predict_grid(m, "not_a_var", type = "harmonic"), "must be one of")
})

test_that("evinf_scale_log1p() picks transform= or trans= by ggplot2 version (round8 0.1)", {
  skip_if_not_installed("ggplot2")

  # round9 0.2 (review §1, failure 2): forcing the modern (transform =)
  # branch via ggplot2_version still hands transform = to whatever ggplot2 is
  # actually installed -- that argument doesn't exist there until 3.5.0, so
  # this expectation needs a real ggplot2 >= 3.5.0, not just the un-versioned
  # skip above. evinf_scale_log1p() itself is unchanged; only this test's
  # environment assumption was wrong.
  skip_if_not_installed("ggplot2", "3.5.0")
  new <- evinf:::evinf_scale_log1p("x", ggplot2_version = package_version("3.5.0"))
  expect_s3_class(new, "ScaleContinuousPosition")
  expect_identical(new$trans$name, "log1p")

  old <- evinf:::evinf_scale_log1p("y", ggplot2_version = package_version("3.4.4"))
  expect_s3_class(old, "ScaleContinuousPosition")
  expect_identical(old$trans$name, "log1p")

  expect_error(evinf:::evinf_scale_log1p("z"), "should be one of")
})

test_that("each plot type returns a ggplot", {
  withr::local_pdf(NULL)  # round15 0.6: draw to a null device, not Rplots.pdf
  skip_if_not_installed("ggplot2")
  m <- fit_evzinb_fast(n_bootstraps = 5)

  expect_s3_class(plot(m, type = "states", variable = "x1"), "ggplot")
  expect_s3_class(plot(m, type = "prediction", variable = "x1"), "ggplot")
  expect_s3_class(plot(m, type = "coefficients"), "ggplot")
  expect_s3_class(plot(m, type = "ppc"), "ggplot")
  expect_s3_class(plot(m, type = "ppc_quantiles"), "ggplot")
})

test_that("ppc_quantiles works for evinb too", {
  withr::local_pdf(NULL)  # round15 0.6: draw to a null device, not Rplots.pdf
  skip_if_not_installed("ggplot2")
  m <- fit_evinb_fast(n_bootstraps = 5)
  expect_s3_class(plot(m, type = "ppc_quantiles"), "ggplot")
})

test_that("plot() needs a variable for states / prediction and bootstraps for coefficients", {
  withr::local_pdf(NULL)  # round15 0.6: draw to a null device, not Rplots.pdf
  skip_if_not_installed("ggplot2")
  m0 <- fit_evzinb_fast(bootstrap = FALSE)
  expect_error(plot(m0, type = "states"), "variable")
  expect_error(plot(m0, type = "prediction"), "variable")
  expect_error(plot(m0, type = "coefficients"), "bootstrap = TRUE")
})

# round13h A1: 13g reported all-NA predict_grid(confint = TRUE) intervals on
# sim_evzinb. The grid -> predict() path is sound (this test guards it, with
# and without the exposure offset, and for the factor covariate g); the NA
# rows came from plot(type = "prediction") drawing its ribbon over the
# quantile series, which carry no interval (see the next test).
test_that("predict_grid(confint = TRUE) is finite and brackets the estimate on sim_evzinb (round13h A1)", {
  skip_on_cran()
  data(sim_evzinb, package = "evinf", envir = environment())
  ctrl <- evinf_control(c_search = "ascent")
  fits <- suppressMessages(list(
    offset = evzinb(y ~ x1 + x2 + x3 + g + offset(log(exposure)),
                    data = sim_evzinb, n_bootstraps = 30, boot_seed = 1,
                    multicore = FALSE, control = ctrl),
    plain = evzinb(y ~ x1 + x2 + x3 + g, data = sim_evzinb,
                   n_bootstraps = 30, boot_seed = 1, multicore = FALSE,
                   control = ctrl)
  ))
  for (nm in names(fits)) {
    for (v in c("x1", "g")) {
      g <- predict_grid(fits[[nm]], v, type = "harmonic", n = 10, confint = TRUE)
      info <- paste(nm, v)
      expect_true(all(is.finite(g$conf.low)), info = info)
      expect_true(all(is.finite(g$conf.high)), info = info)
      expect_true(all(g$conf.low <= g$estimate & g$estimate <= g$conf.high),
                  info = info)
    }
  }
  expect_identical(levels(predict_grid(fits$offset, "g", type = "harmonic")$value),
                   c("a", "b", "c"))
})

test_that("plot(type = 'prediction') draws its ribbon without removed-row warnings (round13h A1)", {
  withr::local_pdf(NULL)  # round15 0.6: draw to a null device, not Rplots.pdf
  skip_if_not_installed("ggplot2")
  m <- fit_evzinb_fast(n_bootstraps = 5)
  p <- plot(m, type = "prediction", variable = "x1")
  expect_no_warning(ggplot2::ggplotGrob(p))
  # the ribbon is the harmonic mean's interval only
  ribbon <- Filter(function(l) inherits(l$geom, "GeomRibbon"), p$layers)
  expect_length(ribbon, 1)
  expect_true(all(is.finite(ribbon[[1]]$data$conf.low)))
})
