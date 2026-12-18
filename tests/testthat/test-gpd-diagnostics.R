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

test_that("check_evinf() reports the scale at its floor on the exceedances (round15 G1, round15b A2)", {
  m <- gpd_diag_fit()
  ok <- row_of(check_evinf(m), "GPD scale (kappa) above its floor")
  if (!isTRUE(m$kappa_at_floor)) expect_identical(ok$status, "ok")
  y <- m$data$y
  x2 <- m$data$data$x2
  C <- m$coef$C
  # The floor reached only on a row below C_EV: kappa/C = 0.1 at the
  # smallest x2 among the non-exceedances, above it everywhere else. Since
  # round 15b the bounds bind on the exceedances only, so the floor row is
  # ok and the row below C_EV is counted as outside the bounds.
  j <- which(y < C)[which.min(x2[y < C])]
  stopifnot(all(x2[-j] > x2[j]))
  m1 <- m
  m1$coef$Beta.Scale <- c(log(0.1) - 2 * x2[j] - 0.5, 2)
  r1 <- row_of(check_evinf(m1), "GPD scale (kappa) above its floor")
  expect_identical(r1$status, "ok")
  expect_match(r1$detail, "over the exceedances")
  rb <- row_of(check_evinf(m1), "GPD scale inside its bounds below C_EV")
  expect_identical(rb$status, "note")
  expect_match(rb$detail, "^[0-9]+ rows? below C_EV ha(s|ve) kappa / C_EV outside")
  # ... and on every row, exceedances included.
  m2 <- m
  m2$coef$Beta.Scale <- c(log(0.1), 0)
  r2 <- row_of(check_evinf(m2), "GPD scale (kappa) above its floor")
  expect_identical(r2$status, "warning")
  expect_match(r2$detail, paste0(sum(y >= C), " of the ", sum(y >= C), " exceedances"))
  expect_match(r2$detail, "smaller kappa_floor")
  expect_identical(row_of(check_evinf(m2), "GPD scale inside its bounds below C_EV")$status, "ok")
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

test_that("plot(type = \"c_profile\") overlays the stored Pareto profile (round15 G2)", {
  skip_if_not_installed("ggplot2")
  m <- gpd_diag_fit()
  expect_false(is.null(m$c_profile_pareto))
  p <- plot(m, type = "c_profile")
  expect_s3_class(p, "ggplot")
  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))
  expect_identical(geoms, c("GeomLine", "GeomPoint", "GeomVline", "GeomLine"))
  over <- p$layers[[4]]
  expect_identical(over$aes_params$linetype, "dotted")
  expect_equal(over$data$loglik, m$c_profile_pareto$loglik[is.finite(m$c_profile_pareto$loglik)])
  expect_equal(p$data$c, c_profile(m)$c)
  expect_match(p$labels$caption, "Dotted: the Pareto model")
  expect_identical(plot_c_profile(m)$layers[[4]]$data, over$data)
  # The Pareto anchor's conditional profile is a lower bound of the gpd's
  # exact one wherever both were evaluated (the gpd nests the Pareto).
  both <- merge(c_profile(m), m$c_profile_pareto, by = "c")
  expect_true(all(both$loglik.x >= both$loglik.y - 1e-6))
  # A Pareto fit draws no overlay.
  mp <- gpd_diag_fit(ev = "pareto")
  pp <- plot(mp, type = "c_profile")
  expect_length(pp$layers, 3L)
  expect_null(pp$labels$caption)
})

test_that("plot(type = \"ev_survival\"): empirical against fitted EV survivor (round15 G2)", {
  skip_if_not_installed("ggplot2")
  m <- gpd_diag_fit()
  p <- plot(m, type = "ev_survival")
  expect_s3_class(p, "ggplot")
  expect_identical(unname(vapply(p$layers, function(l) class(l$geom)[1], "")),
                   c("GeomPoint", "GeomLine"))
  y <- m$data$y
  C <- m$coef$C
  emp <- p$layers[[1]]$data
  expect_identical(emp$t, sort(unique(y[y >= C])))
  expect_equal(emp$survivor[1], 1)
  expect_equal(emp$survivor, vapply(emp$t, function(v) mean(y[y >= C] >= v), 1))
  fit <- p$layers[[2]]$data
  expect_equal(fit$survivor[fit$t == C], 1)
  expect_true(all(diff(fit$survivor) <= 0))
  # The fitted survivor is 1 minus the EV-state cdf below t, averaged.
  ep <- predict(m, type = "ev_params")[y >= C, ]
  t1 <- emp$t[3]
  expect_equal(fit$survivor[fit$t == t1],
               mean(1 - evinf:::pgpd_disc(t1 - 1, C, ep$kappa, ep$alpha)))
  scl <- vapply(p$scales$scales, function(s) s$aesthetics[1], "")
  expect_setequal(scl, c("x", "y"))
  expect_true(all(vapply(p$scales$scales, function(s) s$trans$name, "") == "log-10"))
  expect_match(p$labels$subtitle, "generalized Pareto")
  # It works for a Pareto fit: there the survivor is (C_EV / t)^alpha.
  mp <- gpd_diag_fit(ev = "pareto")
  pp <- plot(mp, type = "ev_survival")
  a <- predict(mp, type = "pareto_alpha")[mp$data$y >= mp$coef$C]
  ft <- pp$layers[[2]]$data
  expect_equal(ft$survivor, vapply(ft$t, function(v) mean((mp$coef$C / v)^a), 1))
  expect_match(pp$labels$subtitle, "straight line")
})
