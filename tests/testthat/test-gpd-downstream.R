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
  p <- m
  p$family$ev <- "pareto"
  p$coef$Beta.Scale <- NULL
  p$data$x.sc <- NULL
  p$offset_sc <- NULL
  p$terms$scale <- NULL
  p$xlevels$scale <- NULL
  p
}
zero_scale <- function(m) {
  m$coef$Beta.Scale[] <- 0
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
