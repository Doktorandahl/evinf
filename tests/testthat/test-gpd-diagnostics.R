# round15 Part G: diagnostics and plots for an evinf_family(ev = "gpd") fit.

gpd_diag_fit <- function(..., formula_scale = ~ x2, ev = "gpd", bootstrap = FALSE,
                         control = evinf_control(c.lim = c(50, 1000))) {
  suppressWarnings(suppressMessages(evzinb(
    .rehome_default_formula(y ~ x1), data = evinf_fixture_data("genevzinb2"),
    family = evinf_family(ev = ev), formula_scale = if (ev == "gpd") formula_scale,
    bootstrap = bootstrap, n_bootstraps = 4, boot_seed = 1, multicore = FALSE,
    control = control, ...
  )))
}
row_of <- function(ch, check) ch[ch$check == check, ]

test_that("check_evinf() reports the scale at its floor, saying whether exceedances are there (round15 G1)", {
  m <- gpd_diag_fit()
  ok <- row_of(check_evinf(m), "GPD scale (kappa) above its floor")
  if (!isTRUE(m$kappa_at_floor)) expect_identical(ok$status, "ok")
  y <- m$data$y
  x2 <- m$data$data$x2
  C <- m$coef$C
  # The floor reached only on a row below C_EV: kappa/C = 0.1 at the
  # smallest x2 among the non-exceedances, above it everywhere else.
  j <- which(y < C)[which.min(x2[y < C])]
  stopifnot(all(x2[-j] > x2[j]))
  m1 <- m
  m1$coef$Beta.Scale <- c(log(0.1) - 2 * x2[j], 2)
  r1 <- row_of(check_evinf(m1), "GPD scale (kappa) above its floor")
  expect_identical(r1$status, "warning")
  expect_match(r1$detail, "1 row has kappa / C_EV at the floor")
  expect_match(r1$detail, "none of them is an exceedance")
  expect_match(r1$detail, "smaller kappa_floor")
  # ... and on every row, exceedances included.
  m2 <- m
  m2$coef$Beta.Scale <- c(log(0.1), 0)
  r2 <- row_of(check_evinf(m2), "GPD scale (kappa) above its floor")
  expect_identical(r2$status, "warning")
  expect_match(r2$detail, paste0(sum(y >= C), " of them are exceedances"))
})

test_that("check_evinf() notes the scale at its ceiling (round15 G1)", {
  m <- gpd_diag_fit()
  m$coef$Beta.Scale <- c(0, 0)
  expect_identical(row_of(check_evinf(m), "GPD scale (kappa) below its ceiling")$status, "ok")
  m$coef$Beta.Scale <- c(log(1e3), 0)
  r <- row_of(check_evinf(m), "GPD scale (kappa) below its ceiling")
  expect_identical(r$status, "note")
  expect_match(r$detail, "close to geometric \\(exponential\\)")
  expect_match(r$detail, "kappa_ceiling")
  expect_match(r$detail, "Pareto fit")
  # The real ceiling fit of round15 0.3 (genevzinb2 at C_EV = 58).
  mc <- suppressMessages(evzinb(y ~ x1, data = evinf_fixture_data("genevzinb2"),
                                family = evinf_family(ev = "gpd"), bootstrap = FALSE,
                                control = evinf_control(c.lim = c(55, 60))))
  expect_true(mc$kappa_at_ceiling)
  expect_identical(row_of(check_evinf(mc), "GPD scale (kappa) below its ceiling")$status, "note")
})

test_that("check_evinf() notes an EV-state mass at C_EV above 0.25 (round15 G1)", {
  m <- gpd_diag_fit()
  m$coef$Beta.Scale <- c(0, 0)          # kappa = C_EV: the Pareto
  m$coef$Beta.PL <- c(log(2), 0)
  r <- row_of(check_evinf(m), "EV-state mass at C_EV")
  expect_identical(r$status, "ok")
  m$coef$Beta.Scale <- c(log(0.1), 0)   # kappa = C_EV / 10
  m$coef$Beta.PL <- c(log(10), 0)
  r <- row_of(check_evinf(m), "EV-state mass at C_EV")
  expect_identical(r$status, "note")
  k <- 0.1 * m$coef$C
  expect_match(r$detail, format(signif(1 - (k / (k + 1))^10, 3)))
  # The mass is the GPD pmf at C_EV.
  expect_equal(1 - (k / (k + 1))^10, evinf:::dgpd_disc(m$coef$C, m$coef$C, k, 10))
})

test_that("check_evinf()'s flat-profile rule (round15 G1)", {
  fp <- evinf:::evinf_flat_profile
  p <- data.frame(c = c(50, 60, 70, 80, 90, 100),
                  loglik = c(-110, -101.5, -100, -100.5, -101, -103))
  r <- fp(p)
  expect_identical(c(r$lo, r$hi), c(60, 90))   # within 1.92 of -100
  expect_equal(r$ratio, 1.5)
  expect_false(r$flat)                         # exactly 1.5 is not flat
  p$loglik[p$c == 100] <- -101.9
  expect_true(fp(p)$flat)                      # [60, 100]: 1.67
  p$loglik[p$c %in% c(90, 100)] <- -102
  expect_false(fp(p)$flat)                     # [60, 80]: 1.33
  expect_null(fp(p, type = "conditional"))
  expect_null(fp(NULL))
  # On fits: an exact profile is checked; an ascent fit says it is not.
  m <- gpd_diag_fit()
  r <- row_of(check_evinf(m), "C_EV profile not flat")
  fl <- fp(m$c_profile, m$c_profile_type)
  expect_identical(r$status, if (fl$flat) "note" else "ok")
  ma <- gpd_diag_fit(control = .fast_control())
  expect_match(row_of(check_evinf(ma), "C_EV profile not flat")$detail, "not checked")
  # A Pareto fit's report has none of the gpd rows.
  mp <- gpd_diag_fit(ev = "pareto")
  expect_false(any(grepl("GPD|EV-state mass|profile not flat", check_evinf(mp)$check)))
})
