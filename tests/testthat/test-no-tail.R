# round14 0.3: data with no extreme tail (13j section 7.5). On plain NB data
# (test-hurdle.R's, n = 400, no zero inflation, no extreme tail) a state the
# data do not support drifts slowly toward a boundary in some bootstrap
# replicates: the zero-state intercept heads for -Inf with the
# log-likelihood still rising by about 0.001 a step. The Hessian is then not
# negative definite, so the scaled fallback (13j) cannot stop the fit, and it
# runs to max.no.em.steps. With the fallback on, 2 of 20 mixture replicates
# still did (9 of 20 without it; 0 of 20 hurdle replicates either way). Such
# a fit must say why, not only that it did not converge.

test_that("a fit that runs to the cap on a non-identified direction says why (round14 0.3)", {
  fx <- readRDS(test_path("fixtures", "notail_boot14.rds"))
  # Replicate 14 of 20 (boot_seed = 1) of the mixture fit, from its warm
  # start: the full-sample estimates.
  x.obj <- list(X.multinom.ZC = cbind(x1 = fx$x1), X.multinom.PL = cbind(x1 = fx$x1),
                X.NB = cbind(x1 = fx$x1), X.PL = cbind(x1 = fx$x1),
                weights = rep(1, length(fx$y)), has_weights = FALSE)
  ctl <- evinf_control(c.lim = fx$c.lim, c_search = "ascent")
  fit <- NULL
  utils::capture.output(fit <- evinf:::em_fit(fx$y, x.obj, fx$ini, ctl, full_sample = FALSE))
  expect_false(fit$converge)
  expect_true(fit$degenerate)
  expect_match(fit$degenerate_reason, "Hessian is not negative definite")
  expect_match(fit$degenerate_reason, "zero-state coefficient x1 was still moving")
  # The bootstrap flag keeps em_fit()'s reason.
  flagged <- evinf:::evinf_flag_degenerate(
    list(converge = FALSE, c_converged = TRUE, degenerate_reason = fit$degenerate_reason,
         coef = fit$par.mat), x.obj$X.PL, ctl)
  expect_identical(flagged$degenerate_reason, fit$degenerate_reason)
})

test_that("on plain NB data every replicate converges or is flagged with a reason (round14 0.3)", {
  skip_on_cran()
  set.seed(99)
  n <- 400
  x1 <- rnorm(n)
  y <- rnbinom(n, mu = exp(1.2 + 0.3 * x1), size = 1 / 0.5)
  d <- data.frame(y = y, x1 = x1)
  for (zero in c("mixture", "hurdle")) {
    m <- suppressWarnings(suppressMessages(evzinb(
      y ~ x1, data = d, family = evinf_family(zero = zero), bootstrap = TRUE,
      n_bootstraps = 20, boot_seed = 1, multicore = FALSE)))
    conv <- vapply(m$bootstraps, function(b) isTRUE(b$converge), NA)
    deg <- vapply(m$bootstraps, function(b) isTRUE(b$degenerate), NA)
    why <- vapply(m$bootstraps, function(b) b$degenerate_reason %||% NA_character_, "")
    expect_true(all(conv | (deg & !is.na(why) & nzchar(why))), info = zero)
    # None runs silently to the cap: a capped replicate says why.
    capped <- deg & startsWith(ifelse(is.na(why), "", why), "EM did not converge")
    expect_true(all(grepl("Hessian is not negative definite", why[capped])), info = zero)
  }
})
