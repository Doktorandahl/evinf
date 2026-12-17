# round13i B1: bootstrap interval types, opt-in, through one helper
# (evinf_boot_interval()); "percentile" stays the default everywhere.

test_that("evinf_boot_interval() matches hand computations", {
  draws <- c(0.2, 1.1, -0.4, 0.9, 1.7, 0.5, 0.3, 2.4, 0.8, 1.0, 0.0, 1.3)
  th <- 0.6
  lev <- 0.8
  a <- 0.1
  q <- stats::quantile(draws, c(a, 1 - a), names = FALSE)

  expect_equal(c(evinf:::evinf_boot_interval(th, draws, lev, "percentile")), q)
  expect_equal(c(evinf:::evinf_boot_interval(th, draws, lev, "basic")),
               c(2 * th - q[2], 2 * th - q[1]))
  z <- stats::qnorm(0.9)
  expect_equal(c(evinf:::evinf_boot_interval(th, draws, lev, "normal")),
               th + c(-1, 1) * z * stats::sd(draws))
  # 5 of 12 draws are below 0.6 (none equal): z0 = qnorm(5/12).
  z0 <- stats::qnorm(5 / 12)
  p <- stats::pnorm(2 * z0 + c(-z, z))
  expect_equal(c(evinf:::evinf_boot_interval(th, draws, lev, "bc")),
               stats::quantile(draws, p, names = FALSE))
  # A draw equal to the estimate counts one half.
  expect_equal(c(evinf:::evinf_boot_interval(0.5, draws, lev, "bc")),
               stats::quantile(draws, stats::pnorm(2 * stats::qnorm(4.5 / 12) + c(-z, z)),
                               names = FALSE))
  # Every draw above the estimate: p0 is kept at 1 / (2B), not 0.
  bc_low <- evinf:::evinf_boot_interval(-5, draws, lev, "bc")
  expect_true(all(is.finite(bc_low)))
  expect_equal(c(bc_low), stats::quantile(
    draws, stats::pnorm(2 * stats::qnorm(0.5 / 12) + c(-z, z)), names = FALSE))
  # Symmetric draws about the estimate: bc = percentile.
  sym <- c(-2, -1, 1, 2)
  expect_equal(evinf:::evinf_boot_interval(0, sym, 0.5, "bc"),
               evinf:::evinf_boot_interval(0, sym, 0.5, "percentile"))

  # A matrix: one row per column, named.
  m <- cbind(a = draws, b = -draws)
  ci <- evinf:::evinf_boot_interval(c(th, -th), m, lev, "basic")
  expect_equal(rownames(ci), c("a", "b"))
  expect_equal(ci["b", ], -rev(ci["a", ]))
  expect_error(evinf:::evinf_boot_interval(1, m, lev, "basic"), "one theta_hat")
  expect_error(evinf:::evinf_boot_interval(1, draws, lev, "bca"))
})

test_that("confint() type: the default is the old percentile interval (round13i B1)", {
  m <- fit_evzinb_fast(n_bootstraps = 12)
  bm <- evinf:::evinf_boot_coef_matrix(m)
  old <- t(apply(bm, 2L, stats::quantile, probs = c(0.05, 0.95), names = FALSE))
  colnames(old) <- c("5 %", "95 %")
  expect_identical(confint(m, level = 0.9), old)
  expect_identical(confint(m, level = 0.9, type = "percentile"), old)

  est <- coef(m)
  for (ty in c("basic", "normal", "bc")) {
    ci <- confint(m, level = 0.9, type = ty)
    expect_equal(dim(ci), dim(old))
    expect_equal(ci, evinf:::evinf_boot_interval(est, bm, 0.9, ty),
                 ignore_attr = TRUE)
  }
  # "approx", the earlier name, is "normal".
  expect_equal(confint(m, type = "approx"), confint(m, type = "normal"))
  expect_equal(unname(confint(m, parm = "count_x1", type = "normal", level = 0.9)[1, ]),
               unname(est["count_x1"] + c(-1, 1) * stats::qnorm(0.95) * stats::sd(bm[, "count_x1"])))
  mi <- fit_evinb_fast(n_bootstraps = 6)
  expect_equal(dim(confint(mi, type = "bc")), dim(confint(mi)))
})

test_that("tidy(confint = 'bootstrapped') takes ci_type (round13i B1)", {
  m <- fit_evzinb_fast(n_bootstraps = 12)
  t0 <- tidy(m, confint = "bootstrapped", conf_level = 0.9)
  bm <- evinf:::evinf_boot_coef_matrix(m)
  # The default: the percentile interval, as before.
  expect_equal(t0$conf.low[t0$y.level == "count" & t0$term == "x1"],
               unname(stats::quantile(bm[, "count_x1"], 0.05)))
  expect_identical(tidy(m, confint = "bootstrapped", conf_level = 0.9,
                        ci_type = "percentile"), t0)
  for (ty in c("basic", "normal", "bc")) {
    t1 <- tidy(m, confint = "bootstrapped", conf_level = 0.9, ci_type = ty)
    ci <- confint(m, level = 0.9, type = ty)
    expect_equal(t1$conf.low[t1$y.level == "evi" & t1$term == "x2"],
                 unname(ci["evi_x2", 1]))
    expect_equal(t1$conf.high[t1$y.level == "pareto" & t1$term == "(Intercept)"],
                 unname(ci["pareto_(Intercept)", 2]))
    # Only the intervals change.
    expect_identical(t1[setdiff(names(t1), c("conf.low", "conf.high"))],
                     t0[setdiff(names(t0), c("conf.low", "conf.high"))])
  }
  # Centred on the full-sample estimate also with coef_type = "bootstrap_median".
  tb <- tidy(m, confint = "bootstrapped", conf_level = 0.9, ci_type = "normal",
             coef_type = "bootstrap_median")
  expect_equal(tb$conf.low, tidy(m, confint = "bootstrapped", conf_level = 0.9,
                                 ci_type = "normal")$conf.low)
})

test_that("ci_type works on every competitor tidy() and predict() (round13i B1)", {
  skip_on_cran()
  m <- fit_evzinb_fast(n_bootstraps = 8)
  cm <- suppressWarnings(suppressMessages(compare_models(
    m, poisson_comparison = TRUE, zip_comparison = TRUE, hurdle_comparison = TRUE)))
  for (nm in c("nb", "zinb", "poisson", "zip", "hurdle")) {
    x <- cm[[nm]]
    t0 <- suppressWarnings(tidy(x, confint = "bootstrapped", conf_level = 0.9))
    expect_identical(suppressWarnings(tidy(x, confint = "bootstrapped", conf_level = 0.9,
                                           ci_type = "percentile")), t0)
    for (ty in c("basic", "normal", "bc")) {
      t1 <- suppressWarnings(tidy(x, confint = "bootstrapped", conf_level = 0.9,
                                  ci_type = ty))
      expect_true(all(is.finite(t1$conf.low) & is.finite(t1$conf.high)), info = paste(nm, ty))
      expect_true(all(t1$conf.low <= t1$conf.high), info = paste(nm, ty))
      if (ty == "normal") {
        # estimate +/- z * the bootstrap sd (std.error), about the original fit.
        z <- stats::qnorm(0.95)
        expect_equal(t1$conf.low, unname(t1$estimate - z * t1$std.error), info = nm)
      }
    }
    ty_pred <- if (nm %in% c("nb", "poisson")) "predicted" else "zi"
    p0 <- suppressWarnings(predict(x, type = ty_pred, confint = TRUE))
    expect_identical(suppressWarnings(predict(x, type = ty_pred, confint = TRUE,
                                              ci_type = "percentile")), p0)
    p1 <- suppressWarnings(predict(x, type = ty_pred, confint = TRUE, ci_type = "basic"))
    expect_equal(names(p1), names(p0))
    expect_true(all(p1$ci_lb <= p1$ci_ub), info = nm)
  }
  # hurdle: the zero component's intervals are on evinf's P(zero state) scale,
  # so "normal" is centred on the negated pscl estimate.
  th <- suppressWarnings(tidy(cm$hurdle, component = "zero", confint = "bootstrapped",
                              ci_type = "normal"))
  expect_equal((th$conf.low + th$conf.high) / 2,
               unname(-cm$hurdle$full_run$coefficients$zero[th$term]))
})

test_that("predict(confint = TRUE) takes ci_type on every path (round13i B1)", {
  skip_on_cran()
  m <- fit_evzinb_fast(n_bootstraps = 8)
  nd <- m$data$data[1:5, ]
  h0 <- predict(m, newdata = nd, type = "harmonic", confint = TRUE, conf_level = 0.9)
  expect_identical(predict(m, newdata = nd, type = "harmonic", confint = TRUE,
                           conf_level = 0.9, ci_type = "percentile"), h0)
  hb <- predict(m, newdata = nd, type = "harmonic", confint = TRUE, conf_level = 0.9,
                ci_type = "basic", return_bootstraps = TRUE)
  draws <- do.call(rbind, lapply(hb$bootstraps, function(b) b$harmonic))
  q <- apply(draws, 2, stats::quantile, c(0.05, 0.95), names = FALSE)
  expect_equal(hb$ci$ci_lb, 2 * h0$harmonic - q[2, ])
  expect_equal(hb$ci$ci_ub, 2 * h0$harmonic - q[1, ])
  # With pred = "bootstrap_median" the interval is still about the original fit.
  hm <- predict(m, newdata = nd, type = "harmonic", confint = TRUE, conf_level = 0.9,
                ci_type = "basic", pred = "bootstrap_median")
  expect_equal(hm$ci_lb, hb$ci$ci_lb)

  for (ty in c("counts", "pareto_alpha", "zi", "evinf", "count_state", "explog")) {
    for (ct in c("normal", "bc")) {
      p <- suppressWarnings(predict(m, newdata = nd, type = ty, confint = TRUE, ci_type = ct))
      expect_equal(nrow(p), 5L, info = paste(ty, ct))
      expect_true(all(p$ci_lb <= p$ci_ub), info = paste(ty, ct))
    }
  }
  q1 <- suppressWarnings(predict(m, newdata = nd, type = "quantile", quantile = 0.9,
                                 confint = TRUE, ci_type = "normal"))
  expect_equal(names(q1), c("q90", "ci_lb", "ci_ub"))
  # several quantiles and exceedance (evinf_boot_ci_matrix())
  qv0 <- predict(m, newdata = nd, type = "quantile", quantile = c(0.5, 0.9), confint = TRUE)
  qv <- predict(m, newdata = nd, type = "quantile", quantile = c(0.5, 0.9), confint = TRUE,
                ci_type = "normal", return_bootstraps = TRUE)
  sd90 <- apply(vapply(qv$bootstraps, function(b) b[, 2], numeric(5)), 1, stats::sd)
  expect_equal(qv$ci$q90_lo, qv0$q90 - stats::qnorm(0.975) * sd90)
  ex <- predict(m, newdata = nd, type = "exceedance", threshold = 100, confint = TRUE,
                ci_type = "bc")
  expect_true(all(c("p_ge_100_lo", "p_ge_100_hi") %in% names(ex)))

  g0 <- predict_grid(m, "x1", n = 4, type = "harmonic", confint = TRUE)
  g1 <- predict_grid(m, "x1", n = 4, type = "harmonic", confint = TRUE, ci_type = "normal")
  expect_equal(g1$estimate, g0$estimate)
  expect_false(isTRUE(all.equal(g1$conf.low, g0$conf.low)))
  # (the harmonic's alpha-floor warning on this small fit is not the point)
  me0 <- suppressWarnings(suppressMessages(marginal_effects(m, variables = "x1")))
  me1 <- suppressWarnings(suppressMessages(marginal_effects(m, variables = "x1",
                                                            ci_type = "normal")))
  expect_equal(me1$conf.low, me0$estimate - stats::qnorm(0.975) * me0$std.error)
})
