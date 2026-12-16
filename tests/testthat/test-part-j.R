# round10 Part J (audit §5.11): engineering -- runtime estimate (J.1),
# chunking (J.2), evinf_bench_data() (J.3).

# --- J.3: evinf_bench_data() -------------------------------------------------

# round11 B2: benchmark-data generation and chunking/runtime-estimate tests;
# kept fast on CI (NOT_CRAN=true) but skipped on CRAN's own check-time budget.
testthat::skip_on_cran()

test_that("evinf_bench_data() is reproducible, correctly shaped, and leaves the caller's RNG state untouched", {
  set.seed(123)
  pre <- .Random.seed
  d1 <- evinf_bench_data(200, seed = 1)
  expect_identical(.Random.seed, pre)

  d2 <- evinf_bench_data(200, seed = 1)
  expect_identical(d1, d2)

  expect_equal(nrow(d1), 200L)
  expect_equal(names(d1), c("y", "x1", "x2", "x3"))
  expect_true(all(d1$y >= 0 & d1$y == round(d1$y)))
  expect_true(mean(d1$y == 0) > 0 && mean(d1$y == 0) < 1)  # a genuine mixture, not degenerate

  d_noseed <- evinf_bench_data(50, seed = NULL)
  expect_equal(nrow(d_noseed), 50L)
})

# round13g A1: one generator for every simulated data set.
test_that("evinf_bench_data() keeps the round-10 bench DGP bit-identical", {
  # Written by the round-10 generator (13f), evinf_bench_data(200, seed = 1).
  ref <- readRDS(test_path("fixtures", "bench_data_200_seed1.rds"))
  expect_identical(evinf_bench_data(200, seed = 1), ref)
  expect_identical(evinf_bench_data(200, seed = 1, model = "evzinb",
                                    scenario = "bench"), ref)
})

test_that("evinf_bench_data() is reproducible by default (seed = 1)", {
  expect_identical(evinf_bench_data(100), evinf_bench_data(100, seed = 1))
  set.seed(5)
  a <- evinf_bench_data(100, seed = NULL)
  set.seed(5)
  b <- evinf_bench_data(100, seed = NULL)
  expect_identical(a, b)
})

test_that("evinf_bench_data() draws evinb data and the example scenario", {
  d <- evinf_bench_data(2000, model = "evinb", latent = TRUE)
  expect_false(any(d$state == "zero"))
  expect_setequal(unique(d$state), c("count", "evi"))
  expect_true(all(d$y[d$state == "evi"] >= 50))

  e <- evinf_bench_data(300, scenario = "example", latent = TRUE)
  expect_named(e, c("y", "x1", "x2", "x3", "g", "exposure", "state"))
  expect_true(all(e$x3 %in% c(0, 1)))
  expect_s3_class(e$g, "factor")
  expect_identical(levels(e$g), c("a", "b", "c"))
  expect_true(all(e$exposure > 0))
  # evzinb and evinb share the covariates of the same seed.
  e2 <- evinf_bench_data(300, scenario = "example", model = "evinb")
  expect_identical(e[c("x1", "x2", "x3", "g", "exposure")],
                   e2[c("x1", "x2", "x3", "g", "exposure")])
  expect_named(evinf_bench_data(10, scenario = "example"),
               c("y", "x1", "x2", "x3", "g", "exposure"))
})

test_that("evinf_bench_data() params override the scenario's defaults", {
  # A larger C moves every extreme-value draw to at least that C.
  d <- evinf_bench_data(2000, params = list(C = 500), latent = TRUE)
  expect_true(all(d$y[d$state == "evi"] >= 500))
  # A partial coefficient vector replaces only the coefficients it names:
  # no zero state at all with a very negative zero-state intercept.
  d0 <- evinf_bench_data(2000, latent = TRUE,
                         params = list(beta_zc = c("(Intercept)" = -50, x1 = 0, x2 = 0)))
  expect_false(any(d0$state == "zero"))
  expect_error(evinf_bench_data(10, params = list(foo = 1)), "unknown `params`")
  expect_error(evinf_bench_data(10, params = list(1)), "named list")
  expect_error(evinf_bench_data(10, params = list(beta_nb = c(z = 1))), "named from")
  expect_error(evinf_bench_data(10, params = list(C = c(1, 2))), "single number")
  expect_error(evinf_bench_data(10, params = list(exposure_sdlog = 1)),
               "unknown `params`")
})

test_that("evinf_bench_data() produces data evzinb() fits successfully, at small and large n", {
  d <- evinf_bench_data(300, seed = 7)
  m <- suppressMessages(suppressWarnings(
    evzinb(y ~ x1 + x2 + x3, data = d, bootstrap = FALSE, verbose = FALSE)
  ))
  expect_true(m$converge)

  d_big <- evinf_bench_data(5000, seed = 8)
  m_big <- suppressMessages(suppressWarnings(
    evzinb(y ~ x1 + x2 + x3, data = d_big, bootstrap = FALSE, verbose = FALSE)
  ))
  expect_true(m_big$converge)
})

# --- J.1: bootstrap runtime projection --------------------------------------

test_that("evinf_estimate_boot_runtime() emits only when verbose = TRUE or the projection exceeds 60s", {
  fake_bootrun <- function(spec, blk, tv) {
    Sys.sleep(0.001)
    list(ok = TRUE)
  }

  # n_bootstraps <= 4: the probe would cover every replicate, so there is
  # nothing left to project -- no message regardless of verbose.
  expect_no_message(
    evinf:::evinf_estimate_boot_runtime(fake_bootrun, list(), NULL, NULL, 4, 1L, verbose = TRUE)
  )
  expect_no_message(
    evinf:::evinf_estimate_boot_runtime(fake_bootrun, list(), NULL, NULL, 2, 1L, verbose = FALSE)
  )

  # verbose = TRUE: always messages, even for a fast (well under 60s) projection.
  expect_message(
    evinf:::evinf_estimate_boot_runtime(fake_bootrun, list(), NULL, NULL, 8, 1L, verbose = TRUE),
    "projected bootstrap runtime"
  )

  # verbose = FALSE, fast probe -> projection well under 60s: silent.
  expect_no_message(
    evinf:::evinf_estimate_boot_runtime(fake_bootrun, list(), NULL, NULL, 8, 1L, verbose = FALSE)
  )

  # verbose = FALSE, but a large n_bootstraps projects > 60s from the same
  # per-replicate time: messages anyway (past 10 minutes, the round13g D1
  # message, "projected to take").
  expect_message(
    evinf:::evinf_estimate_boot_runtime(fake_bootrun, list(), NULL, NULL, 200000, 1L, verbose = FALSE),
    "projected bootstrap runtime|projected to take"
  )
})

test_that("evinf_estimate_boot_runtime()'s probe does not change the real dispatch's bootstrap output", {
  # The probe fits positions 1..k under the *same* boot_seed as the real
  # dispatch, which keeps them (round13f C2) -- this is an end-to-end
  # regression guard: two full evzinb() bootstrap runs with the same seed give
  # identical boot_id sequences (the actual resampling, which is what the
  # real dispatch's reproducibility promise is about).
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  ctrl <- .ascent_control(c.lim = c(50, 1000), init.C = 200)
  m1 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = TRUE, n_bootstraps = 8,
    multicore = FALSE, boot_seed = 999, control = ctrl, verbose = FALSE
  )))
  m2 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = TRUE, n_bootstraps = 8,
    multicore = FALSE, boot_seed = 999, control = ctrl, verbose = FALSE
  )))
  same <- mapply(function(a, b) isTRUE(all.equal(a$boot_id, b$boot_id)),
                 m1$bootstraps, m2$bootstraps)
  expect_true(all(same))
})

test_that("the runtime probe's replicates are the run's first ones, fitted once (round13f C2)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  ctrl <- .ascent_control(c.lim = c(50, 1000), init.C = 200)
  n_fit <- 0L
  real <- evinf:::bootrun_evzinb
  run <- function() suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = TRUE, n_bootstraps = 7,
    multicore = FALSE, boot_seed = 999, control = ctrl, verbose = FALSE
  )))
  local_mocked_bindings(
    bootrun_evzinb = function(...) {
      n_fit <<- n_fit + 1L
      real(...)
    },
    .package = "evinf"
  )
  m1 <- run()
  # Seven replicates, each fitted once: the probe's four are kept.
  expect_identical(n_fit, 7L)
  # The same run without a probe.
  local_mocked_bindings(evinf_estimate_boot_runtime = function(...) NULL, .package = "evinf")
  m2 <- run()
  # Leave out the fit time, and the formulas and terms, whose environments
  # differ between any two calls.
  untime <- function(b) {
    b$time <- b$formulas <- b$terms <- NULL
    b
  }
  expect_identical(lapply(m1$bootstraps, untime), lapply(m2$bootstraps, untime))
})

# --- J.2: chunking -----------------------------------------------------------

test_that("evinf_pmap()'s default chunk_size doesn't change results, and neither does evinf_control(chunk_size = )", {
  future::plan("sequential")
  r1 <- evinf:::evinf_pmap(1:20, function(i) runif(2), seed = 7, chunk_size = 1L)
  r5 <- evinf:::evinf_pmap(1:20, function(i) runif(2), seed = 7, chunk_size = 5L)
  rAuto <- evinf:::evinf_pmap(1:20, function(i) runif(2), seed = 7)
  expect_identical(r1, r5)
  expect_identical(r1, rAuto)
})

test_that("evinf_control(chunk_size = )'s default is NULL (\"auto\"), and it validates an explicit override", {
  expect_null(.ascent_control()$chunk_size)
  expect_identical(.ascent_control(chunk_size = 3L)$chunk_size, 3L)
  expect_error(.ascent_control(chunk_size = -1), "positive integer")
  expect_error(.ascent_control(chunk_size = 1.5), "positive integer")
})

test_that("evzinb()'s bootstrap replicates are identical across chunk_size = 1, 3 and the auto default (round10 J.2)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  run_with <- function(cs) {
    suppressMessages(suppressWarnings(evzinb(
      y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = TRUE, n_bootstraps = 12,
      multicore = FALSE, boot_seed = 555,
      control = .ascent_control(c.lim = c(50, 1000), init.C = 200, chunk_size = cs),
      verbose = FALSE
    )))
  }
  m1 <- run_with(1L)
  m3 <- run_with(3L)
  m_auto <- run_with(NULL)
  ids1 <- lapply(m1$bootstraps, `[[`, "boot_id")
  ids3 <- lapply(m3$bootstraps, `[[`, "boot_id")
  ids_auto <- lapply(m_auto$bootstraps, `[[`, "boot_id")
  expect_identical(ids1, ids3)
  expect_identical(ids1, ids_auto)
})

test_that("evzinb()/evinb() bootstrap dispatch: no message for a short run, and a message under verbose = TRUE for n_bootstraps > 4", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  ctrl <- .ascent_control(c.lim = c(50, 1000), init.C = 200)

  expect_no_message(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = TRUE, n_bootstraps = 8,
    multicore = FALSE, boot_seed = 1, control = ctrl, verbose = FALSE
  )))

  expect_message(
    suppressWarnings(evinb(
      y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = TRUE, n_bootstraps = 8,
      multicore = FALSE, boot_seed = 1, control = ctrl, verbose = TRUE
    )),
    "projected bootstrap runtime"
  )
})
