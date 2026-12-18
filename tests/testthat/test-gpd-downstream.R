# round15 Part E: the functions downstream of estimation for an
# evinf_family(ev = "gpd") fit.

gpd_ds_fit <- function(..., formula_scale = ~ x1, bootstrap = FALSE,
                       data = NULL, fn = evinf::evzinb, family = NULL) {
  data <- data %||% evinf_fixture_data("genevzinb2")
  family <- family %||% evinf_family(ev = "gpd")
  suppressMessages(fn(
    y ~ x1 + x2 + x3, data = data, family = family,
    formula_scale = formula_scale, bootstrap = bootstrap, n_bootstraps = 3,
    boot_seed = 1, multicore = FALSE, control = .fast_control(), ...
  ))
}

# The same fit relabelled as ev = "pareto" (its scale block dropped): with
# Beta.Scale = 0 the GPD is exactly the Pareto, so every downstream quantity
# of the two must agree.
as_pareto_twin <- function(m) {
  strip <- function(p) {
    if (inherits(p, "try-error")) return(p)
    p$family$ev <- "pareto"
    p$coef$Beta.Scale <- NULL
    p$data$x.sc <- NULL
    p$offset_sc <- NULL
    p$terms$scale <- NULL
    p$xlevels$scale <- NULL
    p
  }
  p <- strip(m)
  if (!is.null(p$bootstraps)) p$bootstraps <- lapply(p$bootstraps, strip)
  p
}
zero_scale <- function(m) {
  m$coef$Beta.Scale[] <- 0
  if (!is.null(m$bootstraps)) {
    m$bootstraps <- lapply(m$bootstraps, function(b) {
      if (!inherits(b, "try-error")) b$coef$Beta.Scale[] <- 0
      b
    })
  }
  m
}

# The four count x zero families, each on its own data (evinb has no zero
# state).
gpd_family_fits <- function() {
  sim <- evinf::sim_evzinb
  list(
    nb_mixture = gpd_ds_fit(),
    poisson_hurdle = gpd_ds_fit(
      data = sim, family = evinf_family(count = "poisson", zero = "hurdle", ev = "gpd")
    ),
    nb_hurdle = gpd_ds_fit(
      data = sim, family = evinf_family(zero = "hurdle", ev = "gpd")
    ),
    evinb = gpd_ds_fit(fn = evinf::evinb, data = evinf::sim_evinb)
  )
}

test_that("evinf_pmf()/evinf_cdf() use the discretised GPD (round15 E1)", {
  fits <- gpd_family_fits()
  for (nm in names(fits)) {
    m <- fits[[nm]]
    is_zinb <- inherits(m, "evzinb")
    dp <- evinf:::evinf_dist_params(m)
    expect_false(is.null(dp$kappa), info = nm)
    expect_equal(dp$kappa, m$coef$C * exp(drop(cbind(1, m$data$x.sc) %*% m$coef$Beta.Scale)),
                 tolerance = 1e-14, ignore_attr = TRUE, info = nm)
    support <- 0:200
    pmf <- evinf:::evinf_pmf(m, support = support)
    cdf <- evinf:::evinf_cdf(m, support = support)
    # The pmf against its definition, state by state.
    d_evi <- outer(seq_len(nrow(pmf)), support, function(i, y) {
      evinf:::pgpd_disc(y, m$coef$C, dp$kappa[i], dp$pl_alpha[i]) -
        evinf:::pgpd_disc(y - 1, m$coef$C, dp$kappa[i], dp$pl_alpha[i])
    })
    d_rest <- evinf:::evinf_dmix(matrix(support, nrow(pmf), length(support), byrow = TRUE),
                                 dp$nb_mu, dp$nb_alpha, dp$pl_alpha, dp$C,
                                 cbind(dp$probabilities[, 1:2], 0), family = dp$family)
    expect_equal(pmf, d_rest + dp$probabilities[, 3] * d_evi, tolerance = 1e-10,
                 ignore_attr = TRUE, info = nm)
    expect_equal(cdf, t(apply(pmf, 1, cumsum)), tolerance = 1e-12,
                 ignore_attr = TRUE, info = nm)
    # The quantile inverts the cdf: F(q) >= p > F(q - 1).
    for (p in c(0.5, 0.9, 0.99)) {
      q <- evinf:::mixture_quantile(p, dp$pl_alpha, dp$C, dp$nb_mu, dp$nb_alpha,
                                    dp$probabilities, family_count = dp$family$count,
                                    family_zero = dp$family$zero, kappa = dp$kappa)
      Fq <- evinf:::mixture_p(q, dp$pl_alpha, dp$C, dp$nb_mu, dp$nb_alpha,
                              dp$probabilities, dp$family$count, dp$family$zero,
                              kappa = dp$kappa)
      Fq1 <- evinf:::mixture_p(q - 1, dp$pl_alpha, dp$C, dp$nb_mu, dp$nb_alpha,
                               dp$probabilities, dp$family$count, dp$family$zero,
                               kappa = dp$kappa)
      Fq1[q == 0] <- 0  # mixture_p() is not defined below 0
      expect_true(all(Fq >= p - 1e-12 & Fq1 < p), info = paste(nm, p))
    }
    # newdata: the scale design is rebuilt from it.
    nd <- m$data$data[c(3, 1, 7), ]
    expect_equal(evinf:::evinf_pmf(m, newdata = nd, support = support),
                 pmf[c(3, 1, 7), ], tolerance = 1e-14, ignore_attr = TRUE, info = nm)
  }
})

test_that("the GPD log-pmf is quiet below C_EV (round15 E1)", {
  expect_no_warning(lp <- evinf:::dgpd_disc(0:10, 5, 2, 1.5, log = TRUE))
  expect_identical(lp[1:5], rep(-Inf, 5))
  expect_identical(lp[6:11], evinf:::dgpd_disc(5:10, 5, 2, 1.5, log = TRUE))
  expect_true(is.na(evinf:::dgpd_disc(NA_real_, 5, 2, 1.5, log = TRUE)))
})

test_that("at Beta.Scale = 0 the gpd pmf/cdf are the Pareto's (round15 E1)", {
  for (m in gpd_family_fits()) {
    g <- zero_scale(m)
    p <- as_pareto_twin(g)
    expect_equal(evinf:::evinf_pmf(g, support = 0:150), evinf:::evinf_pmf(p, support = 0:150),
                 tolerance = 1e-12)
    expect_identical(evinf:::evinf_cdf(g, support = 0:150), evinf:::evinf_cdf(p, support = 0:150))
  }
})

# The C++ E-step's responsibilities at a fit's parameters (the reference the
# R E-step is held to).
cpp_resp <- function(m) {
  evinb <- inherits(m, "evinb")
  x_obj <- list(
    X.multinom.ZC = if (!evinb) m$data$x.multinom.zc,
    X.multinom.PL = m$data$x.multinom.pl, X.NB = m$data$x.nb, X.PL = m$data$x.pl,
    X.Scale = m$data$x.sc, offset.sc = m$offset_sc
  )
  ext <- evinf:::em_extend_design(x_obj, length(m$data$y))
  par <- m$coef
  par$Alpha.NB <- par$Alpha.NB %||% 0.01
  if (evinb) par$Beta.multinom.ZC <- -100
  r <- evinf:::evinf_gpd_responsibilities(m$data$y, ext, par, m$coef$C, m$family,
                                          m$control)
  if (evinb) r[, -1] else r
}

test_that("the R E-step's GPD branch equals the C++ E-step (round15 E1)", {
  fits <- gpd_family_fits()
  fits$at_floor <- gpd_ds_fit(formula_scale = ~ 1)
  for (nm in names(fits)) {
    m <- fits[[nm]]
    expect_lt(max(abs(as.matrix(m$resp) - cpp_resp(m))), 1e-12, label = nm)
  }
  # The scale's ceiling corner (kappa / C_EV = 1e3).
  g2 <- evinf_fixture_data("genevzinb2")
  m <- suppressMessages(evzinb(
    y ~ x1, data = g2, family = evinf_family(ev = "gpd"), bootstrap = FALSE,
    control = evinf_control(c.lim = c(55, 60))
  ))
  expect_true(m$kappa_at_ceiling)
  expect_lt(max(abs(as.matrix(m$resp) - cpp_resp(m))), 1e-12)
})

test_that("classify_states()/state_table() take a gpd fit (round15 E1)", {
  for (m in gpd_family_fits()) {
    cs <- classify_states(m)
    post <- as.matrix(m$resp)
    if (ncol(post) == 2) post <- cbind(0, post)
    expect_equal(unname(cbind(cs$posterior_zero, cs$posterior_count, cs$posterior_evi)),
                 unname(post))
    # newdata (with the response) recomputes the posterior through the R
    # E-step, and agrees with the stored one.
    nd <- m$data$data[c(5, 2, 9, 40), ]
    csn <- classify_states(m, newdata = nd)
    expect_equal(csn$posterior_evi, cs$posterior_evi[c(5, 2, 9, 40)], tolerance = 1e-12,
                 ignore_attr = TRUE)
    expect_equal(csn$prior_evi, cs$prior_evi[c(5, 2, 9, 40)], tolerance = 1e-12,
                 ignore_attr = TRUE)
    st <- state_table(m)
    expect_s3_class(st, "evinf_state_table")
    expect_identical(sum(st$counts), nrow(m$data$data))
  }
  # At Beta.Scale = 0, the gpd posterior on newdata is the Pareto's.
  g <- zero_scale(gpd_family_fits()$nb_mixture)
  nd <- g$data$data
  expect_equal(classify_states(g, newdata = nd), classify_states(as_pareto_twin(g), newdata = nd),
               tolerance = 1e-12)
})

test_that("simulate()/revzinb_fit()/revinb_fit() draw the GPD EV state (round15 E2)", {
  fits <- gpd_family_fits()
  for (nm in names(fits)) {
    m <- fits[[nm]]
    # At Beta.Scale = 0, the same seed draws exactly the Pareto's values.
    g <- zero_scale(m)
    expect_identical(simulate(g, nsim = 3, seed = 11), simulate(as_pareto_twin(g), nsim = 3, seed = 11),
                     info = nm)
    draw_fn <- if (inherits(m, "evzinb")) revzinb_fit else revinb_fit
    expect_identical(withr::with_seed(4, draw_fn(g, n_draws = 2)),
                     withr::with_seed(4, draw_fn(as_pareto_twin(g), n_draws = 2)), info = nm)
    # newdata
    nd <- m$data$data[1:7, ]
    expect_length(simulate(m, nsim = 2, seed = 1, newdata = nd)$sim_2, 7)
  }
  # The EV draws follow the fitted GPD: a model that is all EV state, at
  # one row, has the discretised GPD's distribution.
  m <- fits$nb_mixture
  dp <- evinf:::evinf_dist_params(m)
  i <- which.max(dp$kappa / m$coef$C)
  one <- m$data$data[rep(i, 4000), ]
  m1 <- m
  m1$coef$Beta.multinom.PL[] <- 0
  m1$coef$Beta.multinom.PL[1] <- 40   # pr_evi = 1
  m1$coef$Beta.multinom.ZC[] <- 0
  y <- simulate(m1, nsim = 1, seed = 3, newdata = one)$sim_1
  expect_true(all(y >= m$coef$C))
  qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  emp <- stats::quantile(y, qs, type = 1, names = FALSE)
  theo <- evinf:::qgpd_disc(qs, m$coef$C, dp$kappa[i], dp$pl_alpha[i])
  # Monte Carlo: the empirical quantiles sit within a couple of steps of the
  # theoretical ones (the cdf at the empirical quantile is within 3 sd).
  Femp <- evinf:::pgpd_disc(emp, m$coef$C, dp$kappa[i], dp$pl_alpha[i])
  expect_true(all(abs(Femp - qs) < 3 * sqrt(qs * (1 - qs) / 4000) +
                    evinf:::dgpd_disc(emp, m$coef$C, dp$kappa[i], dp$pl_alpha[i])))
  # ... and they are not the Pareto's at the same C_EV and alpha.
  expect_false(isTRUE(all.equal(theo, evinf:::qpareto_disc(qs, m$coef$C, dp$pl_alpha[i]))))
})

# integrate() reference for the GPD tail summaries.
gpd_tail_ref <- function(u, kappa, alpha) {
  num <- function(g) {
    f <- function(t) g(t) * alpha * exp(-alpha * t)
    brk <- sort(unique(c(0, u / kappa * c(0.01, 0.1, 1, 10), c(0.1, 1, 10, 50, 80) / alpha)))
    sum(vapply(seq_len(length(brk) - 1), function(i)
      stats::integrate(f, brk[i], brk[i + 1], rel.tol = 1e-12,
                       subdivisions = 2000L, stop.on.error = FALSE)$value, numeric(1)))
  }
  c(harmonic = 1 / num(function(t) 1 / (u + kappa * expm1(t))),
    explog = exp(num(function(t) t + log(kappa + (u - kappa) * exp(-t)))))
}

test_that("the GPD harmonic and geometric means match integrate() (round15 E3)", {
  grid <- expand.grid(u = c(1, 50, 1000), r = c(0.1, 0.5, 3, 100, 1000),
                      alpha = c(0.01, 0.3, 1, 5, 500))
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    k <- g$r * g$u
    ref <- gpd_tail_ref(g$u, k, g$alpha)
    expect_equal(evinf:::evinf_gpd_harmonic(g$u, k, g$alpha), unname(ref["harmonic"]),
                 tolerance = 1e-10, info = paste(g, collapse = " "))
    expect_equal(evinf:::evinf_gpd_explog(g$u, k, g$alpha), unname(ref["explog"]),
                 tolerance = 1e-10, info = paste(g, collapse = " "))
  }
  # The ceiling corner: kappa / C_EV = 1e3 with large alpha.
  for (u in c(1, 50, 1000)) for (alpha in c(200, 1e3, 1e4, 3e4)) {
    ref <- gpd_tail_ref(u, 1e3 * u, alpha)
    expect_equal(evinf:::evinf_gpd_harmonic(u, 1e3 * u, alpha), unname(ref["harmonic"]),
                 tolerance = 1e-10, info = paste("ceiling", u, alpha))
    expect_equal(evinf:::evinf_gpd_explog(u, 1e3 * u, alpha), unname(ref["explog"]),
                 tolerance = 1e-10, info = paste("ceiling", u, alpha))
  }
  # At kappa = u the corrections vanish exactly: the Pareto's closed forms.
  a <- c(0.01, 0.7, 3, 40)
  expect_identical(evinf:::evinf_gpd_tail_correction(50, 50, a, "inv"), rep(0, 4))
  expect_identical(evinf:::evinf_gpd_tail_correction(50, 50, a, "log"), rep(0, 4))
  expect_equal(evinf:::evinf_gpd_harmonic(50, 50, a), 50 * (1 / a + 1), tolerance = 1e-14)
  expect_equal(evinf:::evinf_gpd_explog(50, 50, a), 50 * exp(1 / a), tolerance = 1e-14)
})

test_that("predict()/fitted()/residuals() take a gpd fit (round15 E3)", {
  fits <- gpd_family_fits()
  fits$boot <- gpd_ds_fit(bootstrap = TRUE)
  types <- c("harmonic", "explog", "counts", "pareto_alpha", "evinf", "states", "all")
  for (nm in names(fits)) {
    m <- fits[[nm]]
    dp <- evinf:::evinf_dist_params(m)
    cnt <- evinf:::evinf_hurdle_mean(dp$nb_mu, m$coef$Alpha.NB, m$family)
    alpha <- evinf:::evinf_clamp_alpha_pl(dp$pl_alpha, 0.01, warn = FALSE)
    expect_equal(
      predict(m, type = "harmonic"),
      dp$probabilities[, 2] * cnt +
        dp$probabilities[, 3] * evinf:::evinf_gpd_harmonic(m$coef$C, dp$kappa, alpha),
      tolerance = 1e-12, ignore_attr = TRUE, info = nm
    )
    expect_equal(
      suppressWarnings(predict(m, type = "explog")),  # alpha_pl < 0.1 warns
      dp$probabilities[, 2] * cnt +
        dp$probabilities[, 3] * evinf:::evinf_gpd_explog(m$coef$C, dp$kappa, alpha),
      tolerance = 1e-12, ignore_attr = TRUE, info = nm
    )
    expect_identical(fitted(m), predict(m, type = "harmonic"), info = nm)
    expect_equal(residuals(m), m$data$y - predict(m, type = "harmonic"),
                 ignore_attr = TRUE, info = nm)
    # object$fitted's tail summaries are predict()'s: the state-weighted
    # combination of the stored geometric mean is predict(type = "explog")
    # (unclamped there; both agree while alpha_pl is above the 0.01 floor).
    if (all(m$fitted$alpha.pl > 0.01)) {
      pr <- predict(m, type = "states")
      expect_equal(pr$pr_count * cnt + pr$pr_evi * m$fitted$pl_exp.E.log.y,
                   suppressWarnings(predict(m, type = "explog")),
                   tolerance = 1e-12, ignore_attr = TRUE, info = nm)
    }
    # The stored tail summaries are the GPD's.
    a <- evinf:::evinf_clamp_alpha_pl(m$fitted$alpha.pl, 0.01, warn = FALSE)
    expect_equal(m$fitted$pl_median, m$coef$C + dp$kappa * (2^(1 / a) - 1),
                 tolerance = 1e-12, ignore_attr = TRUE, info = nm)
    expect_equal(m$fitted$pl_mean, ifelse(a > 1, m$coef$C + dp$kappa / (a - 1), NA),
                 tolerance = 1e-12, ignore_attr = TRUE, info = nm)
    expect_equal(m$fitted$pl_exp.E.log.y, evinf:::evinf_gpd_explog(m$coef$C, dp$kappa, a),
                 tolerance = 1e-12, ignore_attr = TRUE, info = nm)

    # At Beta.Scale = 0 every prediction type, residual and newdata path is
    # the Pareto's.
    g <- zero_scale(m)
    p <- as_pareto_twin(g)
    tps <- if (inherits(m, "evzinb")) c(types, "zi") else types
    for (tp in tps) {
      expect_equal(suppressWarnings(predict(g, type = tp)),
                   suppressWarnings(predict(p, type = tp)), tolerance = 1e-12,
                   info = paste(nm, tp))
    }
    nd <- m$data$data[c(2, 4, 6), ]
    expect_equal(predict(g, newdata = nd, type = "quantile", quantile = c(0.5, 0.95)),
                 predict(p, newdata = nd, type = "quantile", quantile = c(0.5, 0.95)))
    expect_equal(predict(g, newdata = nd, type = "exceedance", threshold = c(10, 100)),
                 predict(p, newdata = nd, type = "exceedance", threshold = c(10, 100)),
                 tolerance = 1e-12)
    expect_equal(residuals(g, type = "quantile", seed = 2),
                 residuals(p, type = "quantile", seed = 2), tolerance = 1e-12)
    if (!is.null(m$bootstraps)) {
      for (tp in c("harmonic", "explog", "quantile")) {
        expect_equal(suppressWarnings(predict(g, type = tp, confint = TRUE, quantile = 0.9)),
                     suppressWarnings(predict(p, type = tp, confint = TRUE, quantile = 0.9)),
                     tolerance = 1e-12, info = paste(nm, tp, "confint"))
      }
      expect_identical(predict(g, type = "draws", n_draws = 2, seed = 5,
                               parameter_uncertainty = TRUE),
                       predict(p, type = "draws", n_draws = 2, seed = 5,
                               parameter_uncertainty = TRUE))
      expect_no_error(predict(m, type = "harmonic", confint = TRUE, pred = "bootstrap_median"))
    }
  }
})

test_that("predict(type = 'ev_params') gives alpha, kappa, kappa/C, xi, sigma (round15 E4)", {
  cols <- c("alpha", "kappa", "kappa_ratio", "xi", "sigma")
  m <- gpd_ds_fit(bootstrap = TRUE)
  ep <- predict(m, type = "ev_params")
  expect_named(ep, cols)
  a <- exp(drop(cbind(1, m$data$x.pl) %*% m$coef$Beta.PL))
  k <- m$coef$C * exp(drop(cbind(1, m$data$x.sc) %*% m$coef$Beta.Scale))
  expect_equal(ep$alpha, a, ignore_attr = TRUE)
  expect_equal(ep$kappa, k, ignore_attr = TRUE)
  expect_equal(ep$kappa_ratio, k / m$coef$C, ignore_attr = TRUE)
  expect_equal(ep$xi, 1 / a, ignore_attr = TRUE)
  expect_equal(ep$sigma, k / a, ignore_attr = TRUE)
  # newdata, keep =, and bootstrap intervals that bracket the estimate.
  nd <- m$data$data[c(4, 8), ]
  nd$id <- c("a", "b")
  epn <- predict(m, newdata = nd, type = "ev_params", keep = "id")
  expect_identical(epn$id, c("a", "b"))
  expect_equal(epn$kappa, ep$kappa[c(4, 8)])
  ci <- predict(m, type = "ev_params", confint = TRUE)
  expect_named(ci, c(cols, paste0(rep(cols, each = 2), c("_lo", "_hi"))), ignore.order = TRUE)
  expect_true(all(ci$kappa_lo <= ci$kappa_hi))
  boots <- evinf:::evinf_usable_bootstraps(m)
  kb <- vapply(boots, function(b) b$coef$C * exp(sum(c(1, m$data$x.sc[1, ]) * b$coef$Beta.Scale)),
               numeric(1))
  expect_equal(ci$kappa_lo[1], unname(stats::quantile(kb, 0.025)))
  expect_equal(ci$kappa_hi[1], unname(stats::quantile(kb, 0.975)))
  # A Pareto fit: the same columns, kappa = C_EV.
  p <- fit_evzinb_fast(bootstrap = FALSE)
  pp <- predict(p, type = "ev_params")
  expect_named(pp, cols)
  expect_identical(pp$kappa, rep(p$coef$C, nrow(pp)))
  expect_identical(pp$kappa_ratio, rep(1, nrow(pp)))
  expect_equal(pp$alpha, predict(p, type = "pareto_alpha"), ignore_attr = TRUE)
  # evinb
  mi <- gpd_ds_fit(fn = evinf::evinb, data = evinf::sim_evinb)
  expect_equal(predict(mi, type = "ev_params")$kappa,
               evinf:::evinf_dist_params(mi)$kappa)
  # The argument check knows the type.
  expect_warning(predict(m, type = "ev_params", threshold = 3), "ignored")
})
test_that("augment()/predict_grid()/oob_evaluation() take a gpd fit (round15 E)", {
  m <- gpd_ds_fit(bootstrap = TRUE)
  au <- augment(m, seed = 1)
  expect_equal(au$.fitted, as.numeric(predict(m, type = "harmonic")))
  expect_equal(au$.resid, residuals(m, type = "quantile", seed = 1))
  expect_equal(au$.post_evi, classify_states(m)$posterior_evi)
  g <- zero_scale(m)
  expect_equal(augment(g, seed = 1), augment(as_pareto_twin(g), seed = 1), tolerance = 1e-12)

  pg <- predict_grid(m, "x1", type = "harmonic", n = 5)
  expect_equal(nrow(pg), 5)
  nd <- tibble::tibble(x1 = pg$value, x2 = mean(m$data$data$x2), x3 = mean(m$data$data$x3))
  expect_equal(pg$estimate, as.numeric(predict(m, newdata = nd, type = "harmonic")))
  # A variable that enters only the scale is a grid variable too.
  m2 <- gpd_ds_fit(formula_scale = ~ x3)
  expect_no_error(predict_grid(m2, "x3", type = "quantile", quantile = 0.9, n = 3))

  oob <- oob_evaluation(m)
  expect_length(oob, 3)
  expect_equal(oob, oob_evaluation(m))
  expect_equal(oob_evaluation(g), oob_evaluation(as_pareto_twin(g)), tolerance = 1e-12)
})

test_that("on hks the R E-step equals the C++ E-step for gpd (round15 E1)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  m <- suppressWarnings(suppressMessages(evzinb(
    osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
      lntpop + brv_AllLag_log + osvAllLagDum + incomp,
    formula_pareto = ~ log1p(troopLag), formula_scale = ~ log1p(troopLag),
    family = evinf_family(ev = "gpd"), data = hks, bootstrap = FALSE,
    control = evinf_control(c_search = "ascent", c.lim = c(190, 200))
  )))
  expect_lt(max(abs(as.matrix(m$resp) - cpp_resp(m))), 1e-12)
})
