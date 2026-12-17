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
  # round13h C2: "auto" by default, a number of seconds on request.
  expect_identical(evinf_control()$c_profile_parallel_min, "auto")
  expect_identical(evinf_control(c_profile_parallel_min = 0.05)$c_profile_parallel_min, 0.05)
  expect_error(evinf_control(c_profile_parallel_min = "fast"), "c_profile_parallel_min")
  expect_identical(evinf_control(c_profile_parallel_min = Inf)$c_profile_parallel_min, Inf)
  expect_error(evinf_control(c_profile_parallel_min = -1), "c_profile_parallel_min")
  expect_error(evinf_control(c_profile_parallel_min = c(1, 2)), "c_profile_parallel_min")
  # A control object saved before round 13g takes the default.
  old <- evinf_control()
  old$c_profile_parallel_min <- NULL
  expect_identical(evinf:::validate_evinf_control(old)$c_profile_parallel_min, "auto")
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
  expect_identical(.drop_control(.fit_profile("auto")), .drop_control(a))
})

# round13h C2: under "auto", the search runs in this process when the ascent
# took less than evinf_parallel_k per-future overheads of the plan.
test_that("\"auto\" compares the ascent with the plan's per-future overhead (round13h C2)", {
  auto <- evinf_control()
  # One worker: in this process, without measuring anything.
  local_mocked_bindings(evinf_future_overhead = function() stop("not measured"))
  expect_true(evinf_profile_sequential(10, auto))
  # A number is a fixed threshold, as in round13g C1.
  expect_true(evinf_profile_sequential(0.04, evinf_control(c_profile_parallel_min = 0.05)))
  expect_false(evinf_profile_sequential(0.06, evinf_control(c_profile_parallel_min = 0.05)))
  # Four workers at 2 ms per future: the threshold is 15 * 2 ms = 30 ms.
  local_mocked_bindings(nbrOfWorkers = function(...) 4L, .package = "future")
  local_mocked_bindings(evinf_future_overhead = function() 0.002)
  expect_identical(evinf_parallel_k, 15)
  expect_true(evinf_profile_sequential(0.029, auto))
  expect_false(evinf_profile_sequential(0.031, auto))
  # The same ascent goes the other way on a plan with 4x the overhead, so
  # the choice follows the ratio, not the machine's speed.
  local_mocked_bindings(evinf_future_overhead = function() 0.008)
  expect_true(evinf_profile_sequential(0.031, auto))
  # A failed probe falls back to 13g's 0.05 s.
  local_mocked_bindings(evinf_future_overhead = function() NA_real_)
  expect_true(evinf_profile_sequential(0.04, auto))
  expect_false(evinf_profile_sequential(0.06, auto))
})

test_that("the per-future overhead is measured once per session and plan (round13h C2)", {
  n <- 0L
  local_mocked_bindings(evinf_measure_future_overhead = function(workers) {
    n <<- n + 1L
    0.001 * workers
  })
  old <- .evinf_session$future_overhead
  on.exit(.evinf_session$future_overhead <- old, add = TRUE)
  .evinf_session$future_overhead <- NULL
  expect_identical(evinf_future_overhead(), 0.001)
  expect_identical(evinf_future_overhead(), 0.001)
  expect_identical(n, 1L)
  local_mocked_bindings(nbrOfWorkers = function(...) 3L, .package = "future")
  expect_identical(evinf_future_overhead(), 0.003)
  expect_identical(n, 2L)
})

test_that("the overhead probe is quick, finite and draws no random numbers (round13h C2)", {
  skip_on_cran()
  skip_if(parallelly::availableCores() < 2L, "needs 2 cores")
  oplan <- future::plan(future::multisession, workers = 2L)
  on.exit(future::plan(oplan), add = TRUE)
  set.seed(42)
  seed_before <- .Random.seed
  secs <- system.time(o <- evinf_measure_future_overhead(2L))[["elapsed"]]
  expect_identical(.Random.seed, seed_before)
  # round13j A4: never 0, even where two empty futures finish within one
  # tick of proc.time() (the Windows CI runner, round 13i).
  expect_true(is.finite(o) && o > 0 && o < 0.5,
              info = sprintf("overhead %s s per future, probe %.2f s", format(o), secs))
  expect_lt(secs, 5)
})

test_that("a probe that times 0 is floored at the timer's resolution (round13j A4)", {
  # Round 13i: on the Windows CI runner every round of two empty futures
  # finished within one tick of proc.time(), so the overhead was 0 and
  # c_profile_parallel_min = "auto" never ran the search in this process.
  local_mocked_bindings(evinf_time_rounds = function(one_round, n) rep(0, n))
  o <- evinf_measure_future_overhead(2L)
  expect_identical(o, evinf_timer_resolution / 2)
  expect_gt(o, 0)
  # A positive measurement is kept as it is.
  local_mocked_bindings(evinf_time_rounds = function(one_round, n) c(0.004, 0.006, 0.005))
  expect_identical(evinf_measure_future_overhead(2L), 0.0025)
  # An ascent that is quick relative to the floored overhead runs in this
  # process, which with a 0 overhead it never did.
  local_mocked_bindings(evinf_time_rounds = function(one_round, n) rep(0, n))
  local_mocked_bindings(nbrOfWorkers = function(...) 2L, .package = "future")
  old <- .evinf_session$future_overhead
  on.exit(.evinf_session$future_overhead <- old, add = TRUE)
  .evinf_session$future_overhead <- NULL
  expect_true(evinf_profile_sequential(0.5 * evinf_parallel_k * evinf_timer_resolution / 2,
                                       evinf_control()))
})
