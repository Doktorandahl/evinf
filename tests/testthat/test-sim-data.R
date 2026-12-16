# round13g A3/A4: the example data sets sim_evzinb and sim_evinb.

test_that("sim_evzinb and sim_evinb are reproduced by their generator calls", {
  expect_identical(
    evinf_bench_data(1000, seed = 1, model = "evzinb", scenario = "example"),
    evinf::sim_evzinb
  )
  expect_identical(
    evinf_bench_data(1000, seed = 1, model = "evinb", scenario = "example"),
    evinf::sim_evinb
  )
})

test_that("the example data have the realised figures their Rd pages quote", {
  z <- evinf_bench_data(1000, seed = 1, model = "evzinb", scenario = "example",
                        latent = TRUE)
  expect_equal(mean(z$state == "evi"), 0.053)
  expect_equal(sum(z$y >= 50), 54L)
  i <- evinf_bench_data(1000, seed = 1, model = "evinb", scenario = "example",
                        latent = TRUE)
  expect_equal(mean(i$state == "evi"), 0.063)
  expect_equal(sum(i$y >= 50), 64L)
  # The tuning targets (round13g A3): an EV share of about 5% and at least
  # 40 observations at or above the true C.
  expect_true(all(c(sum(z$y >= 50), sum(i$y >= 50)) >= 40))
})

test_that("the example DGP's true parameters are the documented ones", {
  p <- evinf:::evinf_sim_defaults("example")
  nm <- c("(Intercept)", "x1", "x2", "x3")
  expect_identical(p$beta_nb, stats::setNames(c(1, 0.5, -0.3, 0.2), nm))
  expect_identical(p$beta_zc, stats::setNames(c(-1, 0, 0.5, 0), nm))
  expect_identical(p$beta_ev, stats::setNames(c(-3.1, 0.6, 0, 0.4), nm))
  expect_identical(p$beta_pl, stats::setNames(c(0.3, -0.3, 0.2, 0), nm))
  expect_identical(p[c("alpha_nb", "C", "exposure_meanlog", "exposure_sdlog")],
                   list(alpha_nb = 0.5, C = 50, exposure_meanlog = 0,
                        exposure_sdlog = 0.5))
})
