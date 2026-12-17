# round13g D1: a bootstrap run projected past 10 minutes gets one message,
# even with verbose = FALSE, that says how to shorten it.

testthat::skip_on_cran()

# The probe's timings, mocked: the first evinf_timed() call is the runtime
# probe (4 replicates), the second the ascent probe of c_boot_search =
# "window".
.mock_timings <- function(probe_secs, ascent_secs, env = parent.frame()) {
  calls <- 0L
  local_mocked_bindings(evinf_timed = function(expr) {
    calls <<- calls + 1L
    list(value = expr, secs = if (calls == 1L) probe_secs else ascent_secs)
  }, .env = env)
  function() calls
}

.boot_fit <- function(n_bootstraps, ...) {
  msgs <- character(0)
  m <- withCallingHandlers(
    suppressWarnings(evinf::evzinb(
      y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = n_bootstraps,
      boot_seed = 7, multicore = FALSE, verbose = FALSE, ...
    )),
    message = function(cnd) {
      msgs[length(msgs) + 1L] <<- conditionMessage(cnd)
      invokeRestart("muffleMessage")
    }
  )
  list(model = m, projected = grep("projected", msgs, value = TRUE))
}

test_that("a long window run names the window, more workers, fewer bootstraps and the ascent", {
  n_calls <- .mock_timings(probe_secs = 400, ascent_secs = 2)
  # 100 s per replicate, 7 more replicates on one worker: 700 s.
  r <- .boot_fit(11, control = evinf_control(c.lim = c(50, 1000),
                                             c_boot_search = "window"))
  expect_length(r$projected, 1L)
  msg <- r$projected
  expect_match(msg, "remaining 7 bootstrap replicates", fixed = TRUE)
  expect_match(msg, "11.7 min on 1 worker", fixed = TRUE)
  expect_match(msg, "c_boot_search = \"window\"", fixed = TRUE)
  expect_match(msg, "future::plan(future::multisession", fixed = TRUE)
  expect_match(msg, "n_bootstraps", fixed = TRUE)
  expect_match(msg, "evinf_control(c_boot_search = \"ascent\")", fixed = TRUE)
  # The speed-up is the measured ratio: 100 s against 2 s.
  expect_match(msg, "a replicate took 2 s with it here, against 1.7 min", fixed = TRUE)
  expect_match(msg, "about 50x faster", fixed = TRUE)
  expect_identical(n_calls(), 2L)
})

test_that("a long ascent run does not suggest the ascent, and runs no ascent probe", {
  n_calls <- .mock_timings(probe_secs = 400, ascent_secs = 2)
  r <- .boot_fit(11, control = evinf_control(c.lim = c(50, 1000)))
  expect_length(r$projected, 1L)
  expect_match(r$projected, "c_boot_search = \"ascent\")", fixed = TRUE)
  expect_false(grepl("evinf_control(c_boot_search", r$projected, fixed = TRUE))
  expect_identical(n_calls(), 1L)
})

test_that("a run under 10 minutes keeps the old message, or none", {
  .mock_timings(probe_secs = 100, ascent_secs = 2)
  # 25 s per replicate, 7 more: 175 s, above 60 s.
  r <- .boot_fit(11, control = evinf_control(c.lim = c(50, 1000)))
  expect_length(r$projected, 1L)
  expect_match(r$projected, "This is a rough estimate", fixed = TRUE)
  expect_false(grepl("To shorten the run", r$projected, fixed = TRUE))
})

test_that("the ascent probe does not change the bootstrap replicates", {
  ctl <- evinf_control(c.lim = c(50, 1000), c_boot_search = "window")
  .mock_timings(probe_secs = 400, ascent_secs = 2)
  long <- .boot_fit(11, control = ctl)$model
  .mock_timings(probe_secs = 0, ascent_secs = 0)
  short <- .boot_fit(11, control = ctl)$model
  coefs <- function(m) lapply(m$bootstraps, function(b) b$coef)
  expect_identical(coefs(long), coefs(short))
})

test_that("evinf_long_boot_message() quotes no speed-up the measurement does not show", {
  ctl <- evinf_control(c_boot_search = "window")
  msg <- evinf:::evinf_long_boot_message(900, 4L, 100L, 36, ctl, ascent_per_rep = 30)
  expect_match(msg, "no faster", fixed = TRUE)
  msg <- evinf:::evinf_long_boot_message(900, 4L, 100L, 36,
                                         evinf_control(c_search = "ascent"))
  expect_match(msg, "c_search = \"ascent\"", fixed = TRUE)
  expect_false(grepl("evinf_control(c_boot_search", msg, fixed = TRUE))
})

test_that("the probe's per-replicate cost accounts for replicates run at the same time", {
  # 4 probe replicates, sequential: a quarter of the wall time each.
  expect_equal(evinf:::evinf_probe_per_rep(8, 4L, 1L), 2)
  # On 10 workers they run at once: the wall time is one replicate's cost.
  expect_equal(evinf:::evinf_probe_per_rep(2, 4L, 10L), 2)
  # On 2 workers, two rounds.
  expect_equal(evinf:::evinf_probe_per_rep(4, 4L, 2L), 2)
})
