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

test_that("a scale-only variable moves the EV-state predictions, not the states (round15 F2)", {
  m <- gpd_inf_fit(bootstrap = TRUE, control = .fast_control())   # x2: scale only
  for (tp in c("harmonic", "quantile")) {
    me <- suppressWarnings(marginal_effects(m, variables = "x2", type = tp, quantile = 0.9))
    expect_true(all(me$estimate != 0), info = tp)
  }
  st <- suppressWarnings(marginal_effects(m, variables = "x2", type = "states"))
  expect_true(all(st$estimate == 0))
  # x1 (in every component but the scale) moves the states.
  st1 <- suppressWarnings(marginal_effects(m, variables = "x1", type = "states"))
  expect_true(any(st1$estimate != 0))
})

test_that("marginaleffects methods take a gpd fit; set_coef() round-trips Beta.Scale (round15 F2)", {
  skip_if_not_installed("marginaleffects")
  m <- gpd_inf_fit()
  b <- marginaleffects::get_coef(m)
  expect_true(all(c("scale_(Intercept)", "scale_x2") %in% names(b)))
  m2 <- marginaleffects::set_coef(m, b)
  expect_identical(m2$coef, m$coef)
  b["scale_x2"] <- b["scale_x2"] + 0.5
  m3 <- marginaleffects::set_coef(m, b)
  expect_identical(unname(m3$coef$Beta.Scale[2]), unname(m$coef$Beta.Scale[2]) + 0.5)
  nd <- m$data$data
  expect_false(isTRUE(all.equal(predict(m3, type = "harmonic"), predict(m, type = "harmonic"))))
  expect_identical(predict(m3, type = "states"), predict(m, type = "states"))
  # Exceedance (above C_EV), harmonic and quantile slopes in x2 are non-zero;
  # states' are 0.
  gp <- function(mod, type, ...) marginaleffects::get_predict(mod, newdata = nd, type = type, ...)
  h <- 1e-4
  nd_h <- nd
  nd_h$x2 <- nd_h$x2 + h
  slope <- function(type, ...) {
    (marginaleffects::get_predict(m, newdata = nd_h, type = type, ...)$estimate -
       gp(m, type, ...)$estimate) / h
  }
  expect_true(any(slope("exceedance", threshold = 300) != 0))
  expect_true(any(slope("harmonic") != 0))
  expect_true(any(slope("quantile", quantile = 0.95) != 0))
  expect_true(all(slope("states") == 0))
  mb <- gpd_inf_fit(bootstrap = TRUE, control = .fast_control())  # vcov() needs bootstraps
  s <- suppressWarnings(marginaleffects::avg_slopes(mb, variables = "x2", type = "harmonic"))
  expect_true(all(s$estimate != 0))
})

test_that("emmeans()'s count basis works unchanged on gpd fits (round15 F3)", {
  skip_if_not_installed("emmeans")
  at <- list(x1 = c(0, 1))
  nd <- data.frame(x1 = c(0, 1), x2 = 0)
  for (fn in list(evinf::evzinb, evinf::evinb)) {
    m <- gpd_inf_fit(fn = fn, bootstrap = TRUE, control = .fast_control())
    # (data = : the helper's call names a local `data` recover_data() can't
    # re-evaluate)
    d <- m$data$data
    em <- summary(emmeans::emmeans(m, ~ x1, at = at, type = "response", data = d))
    nm <- intersect(c("rate", "response", "count"), names(em))[1]
    expect_equal(em[[nm]], as.numeric(predict(m, newdata = nd, type = "counts")),
                 tolerance = 1e-8)
    em_link <- summary(emmeans::emmeans(m, ~ x1, at = at, data = d))
    nm_v <- paste0("count_", names(coef(m, component = "count")))
    expect_equal(em_link$SE[1], sqrt(vcov(m)[nm_v[1], nm_v[1]]), tolerance = 1e-8)
  }
  expect_error(
    suppressMessages(emmeans::emmeans(m, ~ x1, at = at, component = "states", data = d)),
    "not implemented|count component only"
  )
})

test_that("tidy() has a scale component and the replicates' floor/ceiling shares (round15 F4)", {
  m <- gpd_inf_fit(bootstrap = TRUE, control = .fast_control())
  ts <- tidy(m, component = "scale")
  expect_identical(ts$term, c("(Intercept)", "x2"))
  expect_equal(ts$estimate, unname(m$coef$Beta.Scale))
  ta <- tidy(m)
  expect_identical(levels(ta$y.level), c("zero", "evi", "count", "pareto", "scale"))
  expect_identical(tail(as.character(ta$y.level), 2), c("scale", "scale"))
  boots <- evinf:::evinf_usable_bootstraps(m)
  expect_equal(attr(ta, "replicates_at_kappa_ceiling"),
               mean(vapply(boots, function(b) isTRUE(b$kappa_at_ceiling), logical(1))))
  expect_false(is.null(attr(ta, "replicates_at_kappa_floor")))
  expect_named(tidy(m, component = "scale", confint = "bootstrapped", ci_type = "normal"),
               c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high"))
  # evinb
  mi <- gpd_inf_fit(fn = evinf::evinb, control = .fast_control())
  expect_identical(levels(suppressMessages(tidy(mi))$y.level), c("evi", "count", "pareto", "scale"))
  # A Pareto fit has no scale component, and no attributes.
  p <- gpd_inf_fit(ev = "pareto", bootstrap = TRUE, control = .fast_control())
  expect_error(tidy(p, component = "scale"), "not available here")
  expect_null(attr(tidy(p), "replicates_at_kappa_floor"))
})

test_that("glance() gains ev_family and the kappa/C_EV range for gpd only (round15 F4)", {
  m <- gpd_inf_fit()
  g <- glance(m)
  i <- match("family", names(g))
  expect_identical(names(g)[i + 1:3], c("ev_family", "min_kappa_ratio", "max_kappa_ratio"))
  expect_identical(g$ev_family, "gpd")
  # round15b A2: over the exceedances (y >= C_EV), the rows the bounds bind on.
  kr <- predict(m, type = "ev_params")$kappa_ratio[m$data$y >= m$coef$C]
  expect_equal(c(g$min_kappa_ratio, g$max_kappa_ratio), range(kr))
  expect_equal(c(g$min_kappa_ratio, g$max_kappa_ratio), c(m$min_kappa_ratio, m$max_kappa_ratio))
  p <- gpd_inf_fit(ev = "pareto")
  expect_false(any(c("ev_family", "min_kappa_ratio") %in% names(glance(p))))
  gm <- gof_map_evinf()
  expect_true(all(c("ev_family", "min_kappa_ratio", "max_kappa_ratio") %in% gm$raw))
})

test_that("summary() shows the scale block and the derived EV-state parameters (round15 F4, F4b)", {
  m <- gpd_inf_fit(bootstrap = TRUE, control = .fast_control())
  s <- summary(m)
  expect_identical(names(s$coefficients), c("count", "zero", "evi", "pareto", "scale"))
  expect_equal(s$coefficients$scale$Estimate, m$coef$Beta.Scale, ignore_attr = TRUE)
  # The derived block is predict(type = "ev_params") summarised.
  ep <- predict(m, type = "ev_params")
  d <- s$ev_derived$table
  expect_identical(d$quantity, c("alpha", "kappa", "kappa_ratio", "xi", "sigma"))
  expect_equal(d$median, vapply(ep, stats::median, numeric(1)), ignore_attr = TRUE)
  expect_equal(d$min, vapply(ep, min, numeric(1)), ignore_attr = TRUE)
  expect_equal(d$max, vapply(ep, max, numeric(1)), ignore_attr = TRUE)
  expect_true(all(d$median_lo <= d$median_hi))
  z <- c(1, stats::median(m$data$data$x2))
  expect_equal(s$ev_derived$ratio_at_median, exp(sum(z * m$coef$Beta.Scale)))
  out <- capture.output(print(s))
  i_par <- grep("^Pareto \\(extreme value\\) component", out)
  i_sc <- grep("^EV-state scale \\(log kappa / C_EV\\)", out)
  i_der <- grep("^EV-state parameters \\(derived\\)", out)
  expect_true(length(i_par) == 1 && length(i_sc) == 1 && length(i_der) == 1)
  expect_true(i_par < i_sc && i_sc < i_der)
  expect_true(any(grepl("^pure Pareto \\(kappa = C_EV\\) at median covariates: kappa/C_EV = ", out)))
  expect_true(any(grepl("95% CI \\(median\\)", out)))
  expect_true(any(grepl("^Scale bounds .*usable bootstraps at floor", out)))
  # Intercept-only scale and Pareto formulas: single values.
  m1 <- gpd_inf_fit(formula_scale = ~ 1, formula_pareto = ~ 1)
  s1 <- suppressMessages(summary(m1))
  expect_true(all(s1$ev_derived$table$min == s1$ev_derived$table$max))
  out1 <- capture.output(print(s1))
  hdr <- out1[grep("^EV-state parameters", out1) + 1]
  expect_match(hdr, "value")
  expect_false(grepl("median", hdr))
  # A Pareto summary has neither block.
  p <- gpd_inf_fit(ev = "pareto")
  sp <- suppressMessages(summary(p))
  expect_null(sp$ev_derived)
  expect_false(any(grepl("EV-state", capture.output(print(sp)))))
})

test_that("print() marks a gpd fit experimental and shows its scale formula (round15 F4, D17)", {
  m <- gpd_inf_fit()
  out <- capture.output(print(m))
  expect_true(any(grepl("gpd EV state \\[experimental\\]", out)))
  expect_true(any(grepl("^ Scale: +~x2|^ Scale: +y ~ x2", out)))
  p <- gpd_inf_fit(ev = "pareto")
  outp <- capture.output(print(p))
  expect_false(any(grepl("experimental|Scale:", outp)))
  # The line before the rule keeps its trailing separator space (as before
  # round 15).
  expect_true(any(grepl(" $", outp[grep("^ ______", outp) - 1])))
})

test_that("update() keeps the EV family, formula_scale and the scale bounds (round15 F5)", {
  g2 <- evinf_fixture_data("genevzinb2")
  ctl <- .fast_control(kappa_floor = 0.2, kappa_ceiling = 500)
  m <- suppressMessages(evzinb(.rehome_default_formula(y ~ x1), data = g2,
                               family = evinf_family(ev = "gpd"),
                               formula_scale = ~ x2, bootstrap = FALSE, control = ctl))
  u <- suppressMessages(update(m))
  expect_identical(u$family, m$family)
  expect_identical(u$coef, m$coef)
  expect_identical(u$log.lik, m$log.lik)
  expect_identical(u$control$kappa_floor, 0.2)
  expect_identical(u$control$kappa_ceiling, 500)
  u2 <- suppressMessages(update(m, formula_scale. = ~ . - x2))
  expect_identical(names(u2$coef$Beta.Scale), "(Intercept)")
  u3 <- suppressMessages(update(m, formula_pareto. = ~ . + x2))
  expect_identical(names(u3$coef$Beta.Scale), c("(Intercept)", "x2"))
  expect_identical(u3$family$ev, "gpd")
  p <- suppressMessages(evzinb(.rehome_default_formula(y ~ x1), data = g2,
                               bootstrap = FALSE, control = .fast_control()))
  expect_error(update(p, formula_scale. = ~ x2), "needs an evinf_family")
  # A Pareto fit's call keeps its own family entry, and gains no scale
  # formula.
  expect_identical(update(p, evaluate = FALSE)$family, p$call$family)
  expect_null(update(p, evaluate = FALSE)$formula_scale)
})

test_that("add_bootstraps() on a gpd fit draws what a fit with that seed draws (round15 F5)", {
  g2 <- evinf_fixture_data("genevzinb2")
  fit <- function(n, seed) suppressWarnings(suppressMessages(evzinb(
    .rehome_default_formula(y ~ x1), data = g2, family = evinf_family(ev = "gpd"),
    formula_scale = ~ x2, n_bootstraps = n, boot_seed = seed, multicore = FALSE,
    control = .fast_control(kappa_ceiling = 300))))
  m <- fit(3, 1)
  a <- suppressWarnings(suppressMessages(add_bootstraps(m, 2, boot_seed = 2)))
  b <- fit(2, 2)
  expect_length(a$bootstraps, 5)
  for (j in 1:2) {
    expect_identical(a$bootstraps[[3 + j]]$coef, b$bootstraps[[j]]$coef)
    expect_identical(a$bootstraps[[3 + j]]$boot_id, b$bootstraps[[j]]$boot_id)
  }
  # A fit's replicates are a prefix of a longer fit's with the same seed, so
  # fit(3, s1) + add_bootstraps(2, s2) is fit(3, s1)'s draws followed by
  # fit(2, s2)'s. Matching fit(5, s1) is ruled out by design: a seed is
  # never reused (audit N4), so the added batch is a fresh stream.
  m5 <- fit(5, 1)
  for (j in 1:3) expect_identical(m5$bootstraps[[j]]$coef, m$bootstraps[[j]]$coef)
  # The replicates ran under the fit's own scale bounds, on their
  # resample's exceedances (round15b A1).
  expect_true(all(vapply(a$bootstraps[4:5], function(r) {
    ex <- g2$y[r$boot_id] >= r$coef$C
    max(exp(cbind(1, g2$x2[r$boot_id][ex]) %*% r$coef$Beta.Scale)) <= 300 * (1 + 1e-8)
  }, logical(1))))
})

test_that("compare_models() takes a gpd fit; the competitors are unchanged (round15 F5)", {
  m <- gpd_inf_fit(bootstrap = TRUE, control = .fast_control())
  p <- gpd_inf_fit(ev = "pareto", bootstrap = TRUE, control = .fast_control())
  cm <- suppressWarnings(suppressMessages(compare_models(m)))
  cp <- suppressWarnings(suppressMessages(compare_models(p)))
  expect_identical(setdiff(names(cm), "model"), setdiff(names(cp), "model"))
  expect_identical(coef(cm$nb), coef(cp$nb))
  expect_identical(cm$model, m)
  expect_no_error(suppressWarnings(compare_fit(cm)))
  expect_no_error(capture.output(print(cm)))
})
