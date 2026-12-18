# round15b Part A (D19): kappa_floor and kappa_ceiling bind on the rows with
# EV-state likelihood, y >= C_EV, and not on every row.

gpd <- evinf_family(ev = "gpd")

# An EVZINB sample with a GPD EV state (kappa_i = 50 exp(0.5 + 0.4 x2_i)),
# and z, a copy of x2 that only the scale formula uses. In `extreme`, one row
# with y = 0 has z = 25: kappa / C_EV = exp(0.5 + 0.4 * 25), about 3.6e4, on
# a row that never enters the EV likelihood.
bounds_data <- function(n = 3000, seed = 7, extreme = FALSE) {
  d <- withr::with_seed(seed, {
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
    y[ev] <- evinf:::rgpd_disc(sum(ev), 50, 50 * exp(0.5 + 0.4 * x2[ev]), exp(0.3 * x1[ev]))
    data.frame(y = y, x1 = x1, x2 = x2, z = x2)
  })
  if (extreme) {
    d$z[which(d$y == 0)[1]] <- 25
  }
  d
}

fit_bounds <- function(d, ...) {
  suppressMessages(evzinb(y ~ x1 + x2, data = d, family = gpd, formula_pareto = ~ x1,
                          formula_scale = ~ z, bootstrap = FALSE,
                          control = evinf_control(c.lim = c(49.5, 50.5), ...)))
}

test_that("a row below C_EV with an extreme scale covariate does not bind the ceiling (round15b A1, A3)", {
  d0 <- bounds_data()
  d1 <- bounds_data(extreme = TRUE)
  m0 <- fit_bounds(d0)
  m1 <- fit_bounds(d1)
  expect_identical(m1$coef$C, 50)
  j <- which(d1$z == 25)
  expect_lt(d1$y[j], m1$coef$C)
  # Under the all-row rule of round 15 the row is far above the ceiling at
  # the fitted coefficients, so that rule would bind there ...
  ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m1), nrow(d1))
  expect_false(evinf:::evinf_scale_feasible(ext, m1$coef$Beta.Scale, m1$control))
  expect_gt(m1$max_kappa_ratio_all, 1e3)
  # ... under the new rule it does not: the row's kappa never enters the
  # likelihood, and the fit is the one without the extreme value.
  expect_true(evinf:::evinf_scale_feasible(ext, m1$coef$Beta.Scale, m1$control,
                                           rows = d1$y >= m1$coef$C))
  expect_false(m1$kappa_at_ceiling)
  expect_equal(m1$coef$Beta.Scale, m0$coef$Beta.Scale, tolerance = 1e-8)
  expect_equal(m1$coef$Beta.PL, m0$coef$Beta.PL, tolerance = 1e-8)
  expect_equal(m1$log.lik, m0$log.lik, tolerance = 1e-10)
  expect_lte(m1$max_kappa_ratio, 1e3)
})

test_that("the stored scale diagnostics describe the exceedances, *_all every row (round15b A2)", {
  d1 <- bounds_data(extreme = TRUE)
  m1 <- fit_bounds(d1)
  ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m1), nrow(d1))
  kr <- evinf:::evinf_kappa_ratio(ext, m1$coef$Beta.Scale)
  exc <- d1$y >= m1$coef$C
  expect_identical(m1$kappa_ratio_range, range(kr[exc]))
  expect_identical(c(m1$min_kappa_ratio, m1$max_kappa_ratio), range(kr[exc]))
  expect_identical(c(m1$min_kappa_ratio_all, m1$max_kappa_ratio_all), range(kr))
  # glance() keeps its columns, over the exceedances.
  g <- glance(m1)
  expect_equal(c(g$min_kappa_ratio, g$max_kappa_ratio), range(kr[exc]))
  # predict() does not clamp the extrapolated row.
  ep <- predict(m1, type = "ev_params")
  expect_equal(max(ep$kappa_ratio), max(kr))
  # No row at or above C_EV (a C_EV outside the data): nothing is bounded.
  kd <- evinf:::evinf_kappa_diagnostics(ext, m1$coef$Beta.Scale, d1$y, 1e9, m1$control)
  expect_true(all(is.na(kd$kappa_ratio_range)))
  expect_false(kd$kappa_at_floor)
  expect_false(kd$kappa_at_ceiling)
  expect_identical(kd$max_kappa_ratio_all, max(kr))
})

test_that("check_evinf() counts the rows below C_EV outside the bounds (round15b A2)", {
  row_of <- function(ch, check) ch[ch$check == check, ]
  m0 <- fit_bounds(bounds_data())
  m1 <- fit_bounds(bounds_data(extreme = TRUE))
  nm <- "GPD scale inside its bounds below C_EV"
  expect_identical(row_of(check_evinf(m0), nm)$status, "ok")
  r <- row_of(check_evinf(m1), nm)
  expect_identical(r$status, "note")
  expect_match(r$detail, "^1 row below C_EV has kappa / C_EV outside \\[0.1, 1000\\]")
  expect_match(r$detail, "predict\\(\\) does not clamp it")
  expect_identical(row_of(check_evinf(m1), "GPD scale (kappa) below its ceiling")$status, "ok")
})

test_that("the bound helpers restrict to the rows they are given (round15b A1)", {
  ext <- list(sc = cbind(1, c(-1, 0, 2, 5)), offset_sc = c(0, 0, 0, 0))
  rows <- c(TRUE, TRUE, TRUE, FALSE)
  # Row 4 (log kappa/C = 5 * 1.5 = 7.5 > log(1000)) is not bounded.
  b <- c(0, 1.5)
  expect_identical(evinf:::evinf_feasible_scale(ext, b, 0.1, 1e3, rows = rows), b)
  expect_false(identical(evinf:::evinf_feasible_scale(ext, b, 0.1, 1e3), b))
  expect_true(evinf:::evinf_scale_feasible(ext, b, evinf_control(), rows = rows))
  expect_false(evinf:::evinf_scale_feasible(ext, b, evinf_control()))
  # No bounded row: unchanged, and feasible.
  none <- rep(FALSE, 4)
  expect_identical(evinf:::evinf_feasible_scale(ext, c(20, 0), 0.1, 1e3, rows = none), c(20, 0))
  expect_true(evinf:::evinf_scale_feasible(ext, c(20, 0), evinf_control(), rows = none))
  # The line search interval over rows 1-3: t = (-1.5, 0, 3); step d = (0, 1)
  # moves t by (-1, 0, 2, 5) * eta.
  iv <- evinf:::evinf_kappa_eta_interval(c(-10, 10), ext, b, c(0, 1), 0.1, 1e3, rows = rows)
  # Row 1 (s = -1) bounds eta above at its floor, row 3 (s = 2) below at its
  # floor and above at its ceiling.
  expect_equal(iv, c(-(3 - log(0.1)) / 2, min(-1.5 - log(0.1), (log(1e3) - 3) / 2)))
  iv_all <- evinf:::evinf_kappa_eta_interval(c(-10, 10), ext, b, c(0, 1), 0.1, 1e3)
  expect_lt(iv_all[2], iv[2])
  # Per candidate C, the range of t over rows with y >= C.
  y <- c(10, 50, 50, 5)
  r <- evinf:::evinf_t_range_by_c(c(-1.5, 0, 3, 7.5), y, c(5, 10, 50, 51))
  expect_equal(unname(r[, "lo"]), c(-1.5, -1.5, 0, Inf))
  expect_equal(unname(r[, "hi"]), c(7.5, 3, 3, -Inf))
  sh <- evinf:::evinf_projection_shift(c(-1.5, 0, 3, 7.5), y, c(5, 10, 50, 51), evinf_control())
  expect_equal(sh, c(log(1e3) - 7.5, 0, 0, 0))
})

test_that("the bounds are re-checked when C_EV moves (round15b A1, A3)", {
  d <- bounds_data()
  m <- fit_bounds(d)
  x_obj <- evinf:::evinf_object_xobj(m)
  par <- evinf:::evinf_object_ini_val(m)
  # A row below C_EV = 50 with a scale far above the ceiling, at y = 12: at
  # C_EV <= 12 it is bounded.
  j <- which(d$y == 12)[1]
  x_obj$X.Scale[j, "z"] <- 25
  ext <- evinf:::em_extend_design(x_obj, nrow(d))
  ctl <- m$control
  expect_true(evinf:::evinf_scale_feasible(ext, par$Beta.Scale, ctl, rows = d$y >= 50))
  expect_false(evinf:::evinf_scale_feasible(ext, par$Beta.Scale, ctl, rows = d$y >= 12))
  # A warm start carried to C_EV = 12 is made feasible there.
  st <- evinf:::evinf_start_at_c(par, 12, d$y, x_obj, gpd, ctl)
  expect_identical(st$C, 12)
  expect_true(evinf:::evinf_scale_feasible(ext, st$Beta.Scale, ctl, rows = d$y >= 12))
  # The relative convention at a candidate that brings the row in is
  # evaluated at the feasible start a fit there would use.
  cand <- c(12, 30, 50)
  prof <- evinf:::em_profile_c(d$y, x_obj, par, cand, family = gpd)
  pr <- evinf:::evinf_profile_rel(prof$profile$loglik, d$y, x_obj, par, cand, gpd, ctl)
  expect_lt(pr$shift[1], 0)
  expect_identical(pr$shift[2:3], c(0, 0))
  p12 <- par
  p12$C <- 12
  p12$Beta.Scale[1] <- p12$Beta.Scale[1] + pr$shift[1]
  expect_equal(pr$loglik[1], evinf:::evinf_loglik_at(d$y, x_obj, p12, gpd), tolerance = 1e-10)
  expect_identical(pr$loglik[2:3], prof$profile$loglik[2:3])
  # The ascent's C_EV update returns parameters feasible at its C_EV.
  for (abs_on in c(TRUE, FALSE)) {
    up <- evinf:::evinf_c_update_both(prof, d$y, x_obj, par, cand, gpd, ctl, absolute = abs_on)
    expect_true(evinf:::evinf_scale_feasible(ext, up$par$Beta.Scale, ctl, rows = d$y >= up$c_hat))
  }
  # The screen ranks the same feasible values.
  ab <- evinf:::evinf_profile_abs(d$y, x_obj, par, cand, gpd, ctl)
  expect_identical(ab[1], -Inf)
})

test_that("every EM step is monotone and feasible on the exceedances (round15b A3)", {
  d <- bounds_data(extreme = TRUE)
  m <- fit_bounds(d)
  x_obj <- evinf:::evinf_object_xobj(m)
  ext <- evinf:::em_extend_design(x_obj, nrow(d))
  par <- evinf:::evinf_object_ini_val(m)
  # A start away from the optimum, with the scale slope large enough that the
  # extreme row below C_EV is far outside the bounds.
  par$Beta.Scale <- c(1.5, 1.2)
  par$Beta.PL <- par$Beta.PL + c(0.3, -0.2)
  rows <- d$y >= par$C
  par$Beta.Scale <- evinf:::evinf_feasible_scale(ext, par$Beta.Scale, 0.1, 1e3, rows = rows)
  expect_false(evinf:::evinf_scale_feasible(ext, par$Beta.Scale, m$control))
  ll <- evinf:::evinf_loglik_at(d$y, x_obj, par, gpd)
  for (i in seq_len(25)) {
    st <- evinf:::em_step(d$y, ext, par, m$control, family = gpd)
    expect_gte(st$log_lik, ll - 1e-8 * abs(ll))
    expect_true(evinf:::evinf_scale_feasible(ext, st$par$Beta.Scale, m$control, rows = rows))
    ll <- st$log_lik
    par <- st$par
  }
})

test_that("a bootstrap replicate bounds its resample's exceedances, with multiplicity (round15b A1)", {
  ext <- list(sc = cbind(1, c(0, 1, 9)), offset_sc = c(0, 0, 0))
  y <- c(60, 60, 0)
  kd <- evinf:::evinf_kappa_diagnostics(ext, c(0, 1), y, 50, evinf_control())
  expect_equal(kd$kappa_ratio_range, exp(c(0, 1)))
  expect_false(kd$kappa_at_ceiling)
  # The same rows resampled (row 2 twice, row 3 three times).
  idx <- c(1, 2, 2, 3, 3, 3)
  ext_b <- list(sc = ext$sc[idx, ], offset_sc = ext$offset_sc[idx])
  kd_b <- evinf:::evinf_kappa_diagnostics(ext_b, c(0, 1), y[idx], 50, evinf_control())
  expect_identical(kd_b$kappa_ratio_range, kd$kappa_ratio_range)
  expect_equal(kd_b$max_kappa_ratio_all, exp(9))
})

test_that("the heaped floor fit reaches the floor through its exceedances, and print() says so (round15b A2, A3, D3)", {
  # 90 of 600 observations at 40, a thin tail above it: the floor binds on
  # the spike of exceedances at C_EV = 40 itself.
  d <- withr::with_seed(11, {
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
  m <- suppressMessages(evzinb(y ~ x1, data = d, family = gpd, bootstrap = FALSE,
                               control = evinf_control(c.lim = c(39, 41))))
  expect_identical(m$coef$C, 40)
  expect_true(m$kappa_at_floor)
  expect_equal(m$min_kappa_ratio, 0.1, tolerance = 1e-8)
  out <- utils::capture.output(print(m))
  expect_true(any(grepl("the GPD scale is at its floor (kappa / C_EV = 0.1) for at least one exceedance (y >= C_EV)",
                        out, fixed = TRUE)))
  expect_false(any(grepl("at its ceiling", out, fixed = TRUE)))
  row_of <- function(ch, check) ch[ch$check == check, ]
  r <- row_of(check_evinf(m), "GPD scale (kappa) above its floor")
  expect_identical(r$status, "warning")
  expect_match(r$detail, paste0(sum(d$y >= 40), " of the ", sum(d$y >= 40), " exceedances"))
})
