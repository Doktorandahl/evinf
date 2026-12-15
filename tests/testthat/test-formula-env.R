# Round 13d D1: formula variables that are not columns of `data` (a degree
# `d` in poly(x1, d), a function `sq` defined in the calling function) are
# resolved in the formula's environment, as lm() does, not looked up as
# columns.

# Fit with every component formula built inside this function, so `d` and
# `sq` exist only in its frame (the formulas' environment).
fit_with_local_vars <- function(fun = evinf::evzinb, n_bootstraps = 2,
                                multicore = FALSE) {
  d <- 2
  sq <- function(x) x^2
  data(genevzinb2, package = "evinf", envir = environment())
  args <- list(
    y ~ poly(x1, d) + x2,
    formula_evi = ~ sq(x1) + x3,
    formula_pareto = ~ poly(x2, d),
    data = genevzinb2,
    control = .fast_control(),
    n_bootstraps = n_bootstraps, boot_seed = 7,
    multicore = multicore, ncores = if (isTRUE(multicore)) 2 else NULL,
    verbose = FALSE
  )
  if (identical(fun, evinf::evzinb)) args$formula_zi <- ~ sq(x2) + poly(x3, d)
  suppressMessages(suppressWarnings(do.call(fun, args)))
}

test_that("evzinb() resolves non-column formula variables in the formula environment (round13d D1)", {
  m <- fit_with_local_vars()
  expect_s3_class(m, "evzinb")
  expect_named(m$coef$Beta.NB, c("(Intercept)", "poly(x1, d)1", "poly(x1, d)2", "x2"))
  expect_named(m$coef$Beta.multinom.ZC, c("(Intercept)", "sq(x2)", "poly(x3, d)1", "poly(x3, d)2"))
  expect_named(m$coef$Beta.multinom.PL, c("(Intercept)", "sq(x1)", "x3"))
  expect_named(m$coef$Beta.PL, c("(Intercept)", "poly(x2, d)1", "poly(x2, d)2"))
  # Only data columns are kept on the model.
  expect_setequal(names(m$data$data), c("y", "x1", "x2", "x3"))
  # The design matrices match lm()'s, from the same formulas.
  data(genevzinb2, package = "evinf", envir = environment())
  d <- 2
  sq <- function(x) x^2
  X <- model.matrix(lm(y ~ sq(x1) + x3, data = genevzinb2))[, -1]
  expect_equal(unname(m$data$x.multinom.pl), unname(X))
  expect_length(m$bootstraps, 2L)
  expect_true(all(vapply(m$bootstraps, function(b) !inherits(b, "try-error"), logical(1))))
  # Predictions on new data evaluate the same terms.
  p <- predict(m, newdata = genevzinb2[1:5, ], type = "harmonic")
  expect_equal(p, predict(m, type = "harmonic")[1:5], tolerance = 1e-8)
  # marginal_effects() / predict_grid() offer only the data columns as
  # covariates, not `d`.
  me <- suppressWarnings(marginal_effects(m))
  expect_setequal(me$variable, c("x1", "x2", "x3"))
  expect_error(predict_grid(m, "d"), "must be one of")
})

test_that("evinb() resolves non-column formula variables in the formula environment (round13d D1)", {
  m <- fit_with_local_vars(evinf::evinb)
  expect_s3_class(m, "evinb")
  expect_named(m$coef$Beta.multinom.PL, c("(Intercept)", "sq(x1)", "x3"))
  expect_named(m$coef$Beta.PL, c("(Intercept)", "poly(x2, d)1", "poly(x2, d)2"))
  expect_length(m$bootstraps, 2L)
})

test_that("non-column formula variables reach multisession bootstrap workers (round13d D1)", {
  skip_on_cran()
  m_seq <- fit_with_local_vars(n_bootstraps = 2, multicore = FALSE)
  m_ms <- fit_with_local_vars(n_bootstraps = 2, multicore = TRUE)
  ok <- vapply(m_ms$bootstraps, function(b) !inherits(b, "try-error"), logical(1))
  expect_true(all(ok))
  expect_identical(lapply(m_ms$bootstraps, `[[`, "boot_id"),
                   lapply(m_seq$bootstraps, `[[`, "boot_id"))
  # And the bootstrap-parallel methods, which ship the formulas to workers.
  p <- suppressWarnings(predict(m_ms, newdata = m_ms$data$data[1:3, ], type = "harmonic",
                                confint = TRUE, multicore = TRUE, ncores = 2))
  expect_equal(nrow(p), 3L)
  expect_true(all(is.finite(p[[1]])))
})

test_that("a variable missing from both data and the formula environment still errors (round13d D1)", {
  data(genevzinb2, package = "evinf", envir = environment())
  expect_error(
    suppressMessages(evinf::evzinb(y ~ x1 + not_a_variable_anywhere, data = genevzinb2,
                                   bootstrap = FALSE, verbose = FALSE)),
    "not_a_variable_anywhere"
  )
})
