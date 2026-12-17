# round14 Part A: the API and parameter plumbing of the generalized Pareto
# extreme-value state, evinf_family(ev = "gpd").

gpd_fit <- function(..., formula_scale = NULL, bootstrap = FALSE, data = NULL,
                    fn = evinf::evzinb) {
  data <- data %||% evinf_fixture_data("genevzinb2")
  suppressMessages(fn(
    y ~ x1 + x2 + x3, data = data, family = evinf_family(ev = "gpd"),
    formula_scale = formula_scale, bootstrap = bootstrap, n_bootstraps = 3,
    boot_seed = 1, multicore = FALSE, control = .fast_control(), ...
  ))
}

test_that("evinf_family() takes ev = 'pareto' / 'gpd' (round14 A1)", {
  expect_identical(evinf_family()$ev, "pareto")
  expect_identical(evinf_family(ev = "gpd")$ev, "gpd")
  expect_error(evinf_family(ev = "lomax"))
  expect_identical(evinf:::evinf_family_ev_code(evinf_family()), 0L)
  expect_identical(evinf:::evinf_family_ev_code(evinf_family(ev = "gpd")), 1L)
  # A family saved before 1.1.0 has no `ev` and is the Pareto model.
  old <- structure(list(count = "nbinom", zero = "mixture"), class = "evinf_family")
  expect_identical(evinf:::evinf_family_ev_code(old), 0L)
  expect_output(print(evinf_family(ev = "gpd")), "ev: +gpd")
  expect_output(print(evinf_family()), "ev: +pareto")
  # The plain-string shorthand still names the count family.
  expect_identical(evinf:::evinf_resolve_family("poisson"),
                   evinf_family(count = "poisson"))
  m <- fit_evzinb_fast(bootstrap = FALSE, family = "poisson")
  expect_identical(m$family$ev, "pareto")
  expect_identical(m$family$count, "poisson")
})

test_that("kappa_floor and init.Beta.Scale are validated and stored (round14 A3, A4)", {
  expect_identical(evinf_control()$kappa_floor, 0.1)
  expect_identical(evinf_control(kappa_floor = 1)$kappa_floor, 1)
  for (bad in list(0, -0.1, 1.5, NA_real_, c(0.1, 0.2), "a")) {
    expect_error(evinf_control(kappa_floor = bad), "kappa_floor")
  }
  expect_error(evinf_control(init.Beta.Scale = "a"), "init.Beta.Scale")
  expect_null(evinf_control()$init.Beta.Scale)
  # A control object saved before 1.1.0 gets the default floor.
  old <- evinf_control()
  old$kappa_floor <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$kappa_floor, 0.1)
})

