# round14 Part C: estimating an evinf_family(ev = "gpd") fit -- the joint
# (Beta.PL, Beta.Scale) M-step, the C_EV profile at a fixed scale, starts,
# the kappa floor and the bootstrap.

gpd <- evinf_family(ev = "gpd")

fit_gpd <- function(data, formula = y ~ x1 + x2 + x3, ..., control = evinf_control(),
                    fn = evinf::evzinb) {
  suppressMessages(fn(formula, data = data, family = gpd, ..., control = control))
}

# A heaped data set: 90 of 600 observations exactly at 40 with a thin tail
# above it. The GPD puts mass at C_EV by shrinking kappa, so the fit sits on
# the floor.
heaped_data <- function() {
  withr::with_seed(11, {
    n <- 600
    x1 <- stats::rnorm(n)
    y <- stats::rnbinom(n, mu = exp(1 + 0.3 * x1), size = 2)
    ev <- sample(n, 90)
    y[ev] <- 40
    tl <- sample(setdiff(seq_len(n), ev), 30)
    y[tl] <- 40 + evinf:::rgpd_disc(30, 0, 30, 1.2)
    y[sample(setdiff(seq_len(n), c(ev, tl)), 150)] <- 0
    data.frame(y = y, x1 = x1)
  })
}

# An EVZINB sample with a GPD EV state: alpha_i = exp(beta_pl' (1, x1)),
# kappa_i = C exp(delta' (1, x2)).
sim_gpd_data <- function(n, seed, C = 50, beta_pl = c(0, 0.3), delta = c(0.5, 0.4)) {
  withr::with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- stats::rnorm(n)
    eta_z <- -1 + 0.3 * x1
    eta_e <- -2 + 0.2 * x2
    den <- 1 + exp(eta_z) + exp(eta_e)
    u <- stats::runif(n)
    state <- ifelse(u < exp(eta_z) / den, 0L, ifelse(u < (exp(eta_z) + 1) / den, 1L, 2L))
    y <- numeric(n)
    nb <- state == 1L
    y[nb] <- stats::rnbinom(sum(nb), mu = exp(1 + 0.5 * x1[nb]), size = 2)
    ev <- state == 2L
    alpha <- exp(beta_pl[1] + beta_pl[2] * x1[ev])
    kappa <- C * exp(delta[1] + delta[2] * x2[ev])
    y[ev] <- evinf:::rgpd_disc(sum(ev), C, kappa, alpha)
    data.frame(y = y, x1 = x1, x2 = x2)
  })
}

test_that("fix_scale = TRUE reproduces the ev = 'pareto' fit (round14 C nesting)", {
  g2 <- evinf_fixture_data("genevzinb2")
  ctl <- evinf_control()
  ctl$fix_scale <- TRUE
  m <- fit_gpd(g2, bootstrap = FALSE, control = ctl)
  mp <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = g2, bootstrap = FALSE))
  expect_identical(unname(m$coef$Beta.Scale), 0)
  expect_equal(coef(m)[names(coef(mp))], coef(mp), tolerance = 1e-8)
  expect_equal(m$log.lik, mp$log.lik, tolerance = 1e-8)
})

test_that("fix_scale = TRUE reproduces the ev = 'pareto' fit on hks (round14 C nesting)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  f <- osvAll ~ troopLag + policeLag + militaryobserversLag
  ctl <- evinf_control()
  ctl$fix_scale <- TRUE
  m <- fit_gpd(hks, f, bootstrap = FALSE, control = ctl)
  mp <- suppressMessages(evzinb(f, data = hks, bootstrap = FALSE))
  # hks's fit stops on a flat ridge (round 13j's scaled rule), and the GPD
  # log-pmf rounds differently from the Pareto one, so the two EM paths stop
  # a few 1e-6 apart along it; the log-likelihoods agree to 1e-8.
  expect_identical(m$coef$C, mp$coef$C)
  expect_equal(m$log.lik, mp$log.lik, tolerance = 1e-8)
  expect_equal(coef(m)[names(coef(mp))], coef(mp), tolerance = 1e-4)
})

test_that("every EM step of a gpd fit raises the log-likelihood (round14 C1)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m0 <- fit_gpd(g2, formula_scale = ~ x1, bootstrap = FALSE)
  x_obj <- evinf:::evinf_object_xobj(m0)
  ext <- evinf:::em_extend_design(x_obj, length(m0$data$y))
  for (start in list(c(0, 0), c(1.5, -0.8), c(-2, 0.3))) {
    par <- evinf:::evinf_object_ini_val(m0)
    par$Beta.PL[] <- 0
    par$Beta.Scale <- evinf:::evinf_feasible_scale(ext, start, 0.1)
    lls <- numeric(40)
    for (i in seq_along(lls)) {
      step <- evinf:::em_step(m0$data$y, ext, par, m0$control, family = gpd)
      par <- step$par
      lls[i] <- step$log_lik
      # The floor holds after every step.
      expect_gte(min(evinf:::evinf_kappa_ratio(ext, par$Beta.Scale)), 0.1 * (1 - 1e-12))
    }
    expect_true(all(diff(lls) >= -1e-8 * abs(lls[-1])), info = paste(start, collapse = " "))
  }
})

test_that("a gpd fit's log-likelihood is at least the pareto fit's (round14 C3)", {
  g2 <- evinf_fixture_data("genevzinb2")
  data(sim_evzinb, package = "evinf", envir = environment())
  for (d in list(g2, sim_evzinb)) {
    mp <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = d, bootstrap = FALSE))
    ctl <- evinf_control(c.lim = mp$coef$C + c(-1e-6, 1e-6))
    mpc <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = d, bootstrap = FALSE, control = ctl))
    for (fs in list(~ 1, ~ x1)) {
      m <- fit_gpd(d, formula_scale = fs, bootstrap = FALSE, control = ctl)
      expect_gte(m$log.lik, mpc$log.lik - 1e-8)
      expect_true(m$converge)
    }
  }
})

test_that("gpd fits run under every count x zero family, with weights and an offset (round14 C1)", {
  g2 <- evinf_fixture_data("genevzinb2")
  g2$wt <- rep(c(0.5, 1, 2), length.out = nrow(g2))
  g2$pop <- exp(seq(-0.2, 0.2, length.out = nrow(g2)))
  for (count in c("nbinom", "poisson")) for (zero in c("mixture", "hurdle")) {
    fam <- evinf_family(count = count, zero = zero, ev = "gpd")
    m <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = g2, family = fam,
                                 formula_scale = ~ x1 + offset(log(pop)),
                                 weights = wt, bootstrap = FALSE))
    expect_true(is.finite(m$log.lik), info = paste(count, zero))
    expect_true(all(is.finite(m$coef$Beta.Scale)), info = paste(count, zero))
    expect_gte(m$kappa_ratio_range[1], 0.1 * (1 - 1e-12))
    expect_equal(rowSums(m$resp), rep(1, nrow(g2)), tolerance = 1e-12)
  }
  mi <- fit_gpd(g2, formula_scale = ~ x2, bootstrap = FALSE, fn = evinf::evinb)
  expect_true(is.finite(mi$log.lik))
})

test_that("the C_EV profile holds the scale block fixed (round14 C2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- fit_gpd(g2, formula_scale = ~ x1, bootstrap = FALSE)
  x_obj <- evinf:::evinf_object_xobj(m)
  par <- evinf:::evinf_object_ini_val(m)
  cands <- sort(unique(m$data$y[m$data$y >= 30]))[1:6]
  prof <- evinf:::em_profile_c(m$data$y, x_obj, par, cands, family = gpd)
  one <- vapply(cands, function(cc) {
    p <- par
    p$C <- cc
    evinf:::evinf_loglik_at(m$data$y, x_obj, p, gpd)
  }, numeric(1))
  expect_equal(prof$profile$loglik, one, tolerance = 1e-12)
  # Each C_EV search runs with the scale block, and the fits agree on the
  # log-likelihood at the C_EV they choose.
  # (On genevzinb2's light tail some C_EV candidates' fits drift toward the
  # exponential-tail limit of the GPD, scale intercept -> Inf, and are flagged
  # degenerate with a warning; see the round 14 report.)
  for (cs in c("ascent", "profile")) {
    mc <- suppressWarnings(fit_gpd(g2, formula_scale = ~ x1, bootstrap = FALSE,
                                   control = evinf_control(c_search = cs)))
    expect_true(is.finite(mc$log.lik), info = cs)
    expect_length(mc$coef$Beta.Scale, 2L)
  }
})

test_that("n_starts jitters the scale block (round14 C4)", {
  iv <- list(Beta.multinom.ZC = 0, Beta.multinom.PL = 0, Beta.NB = 0,
             Alpha.NB = 1, Beta.PL = 0, C = 10, Beta.Scale = c(0, 0))
  j <- withr::with_seed(1, evinf:::evinf_jitter_ini_val(iv, 0.5, c(10, 20)))
  expect_true(all(j$Beta.Scale != 0))
  # Without a scale block the draws are an ev = "pareto" fit's, unchanged.
  iv$Beta.Scale <- NULL
  j0 <- withr::with_seed(1, evinf:::evinf_jitter_ini_val(iv, 0.5, c(10, 20)))
  expect_false("Beta.Scale" %in% names(j0))
  expect_identical(j0$Beta.PL, j$Beta.PL)
  g2 <- evinf_fixture_data("genevzinb2")
  m1 <- fit_gpd(g2, formula_scale = ~ x1, bootstrap = FALSE)
  m3 <- suppressWarnings(fit_gpd(g2, formula_scale = ~ x1, bootstrap = FALSE,
                                 control = evinf_control(n_starts = 3)))
  expect_gte(m3$log.lik, m1$log.lik - 1e-6)
})

test_that("a start below the floor is raised to it (round14 C3)", {
  ext <- list(sc = cbind(1, c(-1, 0, 2)), offset_sc = c(0, -3, 0))
  b <- evinf:::evinf_feasible_scale(ext, c(0, 0.5), 0.1)
  expect_equal(min(evinf:::evinf_kappa_ratio(ext, b)), 0.1)
  expect_identical(evinf:::evinf_feasible_scale(ext, c(5, 0), 0.1), c(5, 0))
})

test_that("a heaped data set reaches the kappa floor and says so (round14 C1, D6)", {
  d <- heaped_data()
  ctl <- evinf_control(c.lim = c(39, 41))
  m <- fit_gpd(d, y ~ x1, bootstrap = FALSE, control = ctl)
  expect_identical(m$coef$C, 40)
  expect_true(m$kappa_at_floor)
  expect_equal(m$kappa_ratio_range[1], 0.1, tolerance = 1e-8)
  mp <- suppressMessages(evzinb(y ~ x1, data = d, bootstrap = FALSE, control = ctl))
  expect_gt(m$log.lik, mp$log.lik)
  # A lower floor lets it go lower, and a fit off the floor says FALSE.
  m2 <- fit_gpd(d, y ~ x1, bootstrap = FALSE,
                control = evinf_control(c.lim = c(39, 41), kappa_floor = 0.02))
  expect_lt(m2$kappa_ratio_range[1], 0.1)
  g2 <- evinf_fixture_data("genevzinb2")
  expect_false(fit_gpd(g2, bootstrap = FALSE)$kappa_at_floor)
})

test_that("a bootstrapped gpd fit reports the scale block (round14 C, A3)", {
  skip_on_cran()
  g2 <- evinf_fixture_data("genevzinb2")
  m <- suppressWarnings(fit_gpd(g2, formula_scale = ~ x1, bootstrap = TRUE,
                                n_bootstraps = 20, boot_seed = 1, multicore = FALSE))
  sc <- c("scale_(Intercept)", "scale_x1")
  expect_true(all(sc %in% names(coef(m))))
  v <- vcov(m)
  expect_true(all(is.finite(diag(v)[sc])))
  ci <- confint(m)
  expect_true(all(ci[sc, 1] <= ci[sc, 2]))
  ce <- coefficient_extractor(m, component = "scale")
  expect_gt(nrow(ce), 10)
  # Every replicate respects the floor on its resample's exceedances
  # (round15b A1: the rows with y >= C_EV, with multiplicity).
  for (b in m$bootstraps) {
    if (!inherits(b, "try-error") && !is.null(b$coef$Beta.Scale)) {
      ex <- g2$y[b$boot_id] >= b$coef$C
      kr <- exp(drop(cbind(1, g2$x1[b$boot_id][ex]) %*% b$coef$Beta.Scale))
      expect_gte(min(kr), 0.1 * (1 - 1e-12))
    }
  }
})

test_that("a gpd fit recovers Beta.PL and the scale (n = 5000, 50 reps; round14 C)", {
  skip_on_cran()
  skip_if(!nzchar(Sys.getenv("EVINF_LONG_TESTS")),
          "set EVINF_LONG_TESTS to run the 50-replicate recovery test")
  truth <- c(pl0 = 0, pl1 = 0.3, sc0 = 0.5, sc1 = 0.4)
  est <- t(vapply(seq_len(50), function(r) {
    d <- sim_gpd_data(5000, seed = 1000 + r)
    m <- fit_gpd(d, y ~ x1 + x2, formula_zi = ~ x1, formula_evi = ~ x2,
                 formula_pareto = ~ x1, formula_scale = ~ x2, bootstrap = FALSE,
                 control = evinf_control(c.lim = c(49, 51)))
    c(m$coef$Beta.PL, m$coef$Beta.Scale)
  }, numeric(4)))
  mc_se <- apply(est, 2, stats::sd) / sqrt(nrow(est))
  expect_true(all(abs(colMeans(est) - truth) <= 2 * mc_se),
              info = paste(round(colMeans(est), 3), collapse = " "))
})

test_that("kappa_ceiling is validated, stored and defaulted (round15 0.3, D13)", {
  expect_identical(evinf_control()$kappa_ceiling, 1e3)
  expect_identical(evinf_control(kappa_ceiling = Inf)$kappa_ceiling, Inf)
  expect_identical(evinf_control(kappa_ceiling = 2)$kappa_ceiling, 2)
  for (bad in list(1, 0.5, -1, NA_real_, c(10, 20), "a")) {
    expect_error(evinf_control(kappa_ceiling = bad), "kappa_ceiling")
  }
  # A control object saved before round 15 gets the default ceiling.
  old <- evinf_control()
  old$kappa_ceiling <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$kappa_ceiling, 1e3)
})

test_that("the line search interval is two-sided under a ceiling (round15 0.3)", {
  ext <- list(sc = cbind(1, c(-1, 0, 1)), offset_sc = c(0, 0, 0))
  # log(kappa / C) = 0 + c(-1, 0, 1) * 0.5 at sc0; the step raises row 3 most.
  sc0 <- c(0, 0.5)
  d <- c(1, 0)
  iv <- evinf:::evinf_kappa_eta_interval(c(-10, 10), ext, sc0, d, 0.1, 10)
  # floor: -1 * 0.5 + eta >= log(0.1); ceiling: 0.5 + eta <= log(10).
  expect_equal(iv, c(log(0.1) + 0.5, log(10) - 0.5))
  # Inf disables the ceiling: the floor alone, as in round 14.
  iv_inf <- evinf:::evinf_kappa_eta_interval(c(-10, 10), ext, sc0, d, 0.1, Inf)
  expect_equal(iv_inf, c(log(0.1) + 0.5, 10))
  expect_identical(
    evinf:::evinf_kappa_eta_interval(c(-10, 10), ext, sc0, d, 0.1),
    iv_inf
  )
})

test_that("a start above the ceiling is lowered to it (round15 0.3)", {
  ext <- list(sc = cbind(1, c(-1, 0, 2)), offset_sc = c(0, 0, 0))
  b <- evinf:::evinf_feasible_scale(ext, c(8, 0.5), 0.1, 1e3)
  expect_equal(max(evinf:::evinf_kappa_ratio(ext, b)), 1e3)
  expect_identical(evinf:::evinf_feasible_scale(ext, c(1, 0), 0.1, 1e3), c(1, 0))
  # Without a ceiling, unchanged.
  expect_identical(evinf:::evinf_feasible_scale(ext, c(8, 0.5), 0.1, Inf), c(8, 0.5))
})

test_that("a light tail stops at the kappa ceiling, converged and usable (round15 0.3, D13)", {
  # genevzinb2 at C_EV = 58: the scale drifts toward the exponential-tail
  # limit. Without a ceiling kappa / C_EV runs past 1e9 (round 14); with the
  # default it stops at 1000 and the fit is converged, not degenerate.
  g2 <- evinf_fixture_data("genevzinb2")
  m <- fit_gpd(g2, bootstrap = FALSE, control = evinf_control(c.lim = c(55, 60)))
  expect_identical(m$coef$C, 58)
  expect_true(m$kappa_at_ceiling)
  expect_false(m$kappa_at_floor)
  expect_lte(m$max_kappa_ratio, 1e3 * (1 + 1e-12))
  expect_equal(m$max_kappa_ratio, 1e3, tolerance = 1e-6)
  expect_identical(m$min_kappa_ratio, m$kappa_ratio_range[1])
  expect_true(m$converge)
  expect_false(isTRUE(m$degenerate))
  m_inf <- suppressWarnings(fit_gpd(
    g2, bootstrap = FALSE, control = evinf_control(c.lim = c(55, 60), kappa_ceiling = Inf)
  ))
  expect_gt(m_inf$max_kappa_ratio, 1e6)
  expect_false(m_inf$kappa_at_ceiling)
  # The ceiling costs log-likelihood only on the drift toward the limit.
  expect_lt(m_inf$log.lik - m$log.lik, 0.1)
  # A fit off the ceiling says FALSE.
  expect_false(fit_gpd(g2, bootstrap = FALSE)$kappa_at_ceiling)
})

test_that("bootstrap replicates at the ceiling are usable, not degenerate (round15 0.3)", {
  skip_on_cran()
  g2 <- evinf_fixture_data("genevzinb2")
  m <- suppressWarnings(fit_gpd(g2, bootstrap = TRUE, n_bootstraps = 20,
                                boot_seed = 1, multicore = FALSE))
  ok <- !vapply(m$bootstraps, function(b) inherits(b, "try-error") || isTRUE(b$degenerate),
                logical(1))
  # 7 of 20 without the ceiling (round 14): 13 ran to max.no.em.steps.
  expect_gte(sum(ok), 15)
  reasons <- vapply(m$bootstraps[!ok], function(b) b$degenerate_reason %||% "", "")
  expect_false(any(grepl("max.no.em.steps", reasons)))
  for (b in m$bootstraps[ok]) {
    expect_lte(b$max_kappa_ratio, 1e3 * (1 + 1e-12))
  }
})

test_that("the degenerate flag checks the scale block (round15 0.4)", {
  coef <- list(Beta.multinom.ZC = c(-1, 0.2), Beta.multinom.PL = c(-2, 0.1),
               Beta.NB = c(1, 0.3), Alpha.NB = 0.5, Beta.PL = c(0.5, 0.1),
               Beta.Scale = c(`(Intercept)` = 0.2, x1 = 0.3), C = 50)
  x_pl <- matrix(c(-1, 0, 1), ncol = 1)
  flag <- function(cf) evinf:::evinf_flag_degenerate(
    list(coef = cf, converge = TRUE, c_converged = TRUE), x_pl, evinf_control()
  )
  ok <- flag(coef)
  expect_false(ok$degenerate)
  big <- coef
  big$Beta.Scale[["x1"]] <- 75
  b <- flag(big)
  expect_true(b$degenerate)
  expect_match(b$degenerate_reason, "coefficient x1 = 75 in Beta.Scale exceeds coef_limit (50)",
               fixed = TRUE)
  nf <- coef
  nf$Beta.Scale[["(Intercept)"]] <- NaN
  b <- flag(nf)
  expect_true(b$degenerate)
  expect_identical(b$degenerate_reason, "non-finite coefficient in Beta.Scale")
  # A Pareto replicate has no scale block and is flagged as before.
  par <- coef
  par$Beta.Scale <- NULL
  expect_false(flag(par)$degenerate)
})
