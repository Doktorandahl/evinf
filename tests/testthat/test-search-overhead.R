# round13g C1: on small data the profile search runs in this process,
# whatever the plan, when the ascent fit was faster than
# c_profile_parallel_min seconds.

.profile_formula <- .rehome_default_formula(y ~ x1 + x2 + x3)

.fit_profile <- function(min_secs) {
  suppressMessages(suppressWarnings(evinf::evzinb(
    .profile_formula, data = genevzinb2, bootstrap = FALSE, verbose = FALSE,
    control = evinf::evinf_control(c_profile_parallel_min = min_secs)
  )))
}

.drop_control <- function(m) {
  m$control <- NULL
  m
}

test_that("evinf_control() validates c_profile_parallel_min", {
  expect_identical(evinf_control()$c_profile_parallel_min, 0.05)
  expect_identical(evinf_control(c_profile_parallel_min = Inf)$c_profile_parallel_min, Inf)
  expect_error(evinf_control(c_profile_parallel_min = -1), "c_profile_parallel_min")
  expect_error(evinf_control(c_profile_parallel_min = c(1, 2)), "c_profile_parallel_min")
  # A control object saved before round 13g takes the default.
  old <- evinf_control()
  old$c_profile_parallel_min <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$c_profile_parallel_min, 0.05)
})

test_that("a fast ascent runs the profile search without futures (round13g C1)", {
  seen <- logical(0)
  real <- evinf_pmap
  local_mocked_bindings(evinf_pmap = function(..., sequential = FALSE) {
    if (identical(list(...)$label, "C_EV candidate")) {
      seen[length(seen) + 1L] <<- isTRUE(sequential)
    }
    real(..., sequential = sequential)
  })
  # An ascent faster than c_profile_parallel_min: always, with Inf. (On a
  # clean build genevzinb2's ascent takes about 8 ms, below the default 0.05
  # s, but how long it takes under test depends on the machine.)
  .fit_profile(Inf)
  expect_gt(length(seen), 0L)
  expect_true(all(seen))
  seen <- logical(0)
  .fit_profile(0)
  expect_gt(length(seen), 0L)
  expect_false(any(seen))
})

test_that("the profile search gives the identical fit with and without futures (round13g C1)", {
  a <- .fit_profile(Inf)
  b <- .fit_profile(0)
  expect_identical(.drop_control(a), .drop_control(b))

  skip_on_cran()
  skip_if(parallelly::availableCores() < 2L, "needs 2 cores")
  oplan <- future::plan(future::multisession, workers = 2L)
  on.exit(future::plan(oplan), add = TRUE)
  expect_identical(.drop_control(.fit_profile(0)), .drop_control(a))
  expect_identical(.drop_control(.fit_profile(0.05)), .drop_control(a))
})
