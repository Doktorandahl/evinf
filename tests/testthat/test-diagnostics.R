# round10 Part G (audit §5.10): multiple starts, trace plots, per-bootstrap
# convergence detail, and check_evinf().

# --- G.1: n_starts ------------------------------------------------------

# round11 B2: multi-start (n_starts > 1) refits several times over; kept fast
# on CI (NOT_CRAN=true) but skipped on CRAN's own check-time budget.
testthat::skip_on_cran()

test_that("n_starts = 1 is bit-identical to a plain fit (round10 G.1)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  m_plain <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE, verbose = FALSE
  )))
  m_explicit <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE, verbose = FALSE,
    control = evinf::evinf_control(n_starts = 1)
  )))
  expect_identical(m_plain$log.lik, m_explicit$log.lik)
  expect_identical(unname(m_plain$coef$Beta.NB), unname(m_explicit$coef$Beta.NB))
  expect_null(m_plain$starts)
  expect_null(m_explicit$starts)
  expect_null(m_plain$start_seed)
})

test_that("n_starts = 10 recovers at least the known-good optimum on the factor example (round10 G.1)", {
  d <- genevzinb2_factor()
  m10 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + g, data = d, bootstrap = FALSE, verbose = FALSE,
    control = .legacy_control(y ~ x1 + g, d, n_starts = 10, start_jitter = 0.5)
  )))
  # round8/round9 review history (under the pre-13e default control): the good optimum on this example is
  # log-lik ~= -253.555; a worse accumulation path can land near -253.68 or
  # below. n_starts = 10 should reach at least the good one (often better).
  expect_gt(m10$log.lik, -253.6)
  expect_s3_class(m10$starts, "tbl_df")
  expect_equal(nrow(m10$starts), 10L)
  expect_setequal(names(m10$starts),
                  c("start", "loglik", "C", "converged", "n_em_steps",
                    "loglik_trace", "c_trace"))
  expect_true(is.numeric(m10$start_seed))
  # the best row's own loglik must equal the fit's reported log-lik
  expect_equal(max(m10$starts$loglik), m10$log.lik, tolerance = 1e-8)
})

test_that("n_starts reproduces with the same start_seed", {
  d <- genevzinb2_factor()
  fit <- function(seed) suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + g, data = d, bootstrap = FALSE, verbose = FALSE, multicore = FALSE,
    start_seed = seed, control = .ascent_control(n_starts = 4, start_jitter = 0.5)
  )))
  m_a <- fit(123)
  m_b <- fit(123)
  expect_identical(m_a$starts$loglik, m_b$starts$loglik)
  expect_identical(m_a$log.lik, m_b$log.lik)
})

test_that("glance()/print() report n_starts / n_starts_at_best (round10 G.1)", {
  d <- genevzinb2_factor()
  m10 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + g, data = d, bootstrap = FALSE, verbose = FALSE,
    control = .ascent_control(n_starts = 5, start_jitter = 0.5)
  )))
  g <- glance(m10)
  expect_equal(g$n_starts, 5L)
  expect_true(g$n_starts_at_best >= 1L && g$n_starts_at_best <= 5L)
  expect_output(print(m10), "starts reached the best log-likelihood")

  m1 <- fit_evzinb_fast(bootstrap = FALSE)
  g1 <- glance(m1)
  expect_true(is.na(g1$n_starts))
  expect_true(is.na(g1$n_starts_at_best))
})

test_that("bootstraps warm-start from the winning (not the default) start (round10 G.1/D7)", {
  # The bootstrap warm-start already reads object$coef directly (unchanged
  # code path); with n_starts > 1 that's the *winning* start's coefficients
  # by construction, since object$coef is only ever set from starts_result$best.
  d <- genevzinb2_factor()
  m10 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + g, data = d, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
    verbose = FALSE, control = .ascent_control(n_starts = 5, start_jitter = 0.5)
  )))
  expect_length(m10$bootstraps, 2L)
  ok <- !vapply(m10$bootstraps, inherits, logical(1), "try-error")
  expect_true(any(ok))
})

# --- G.2: plot(type = "trace") -------------------------------------------

test_that("plot(type = 'trace') works for single- and multi-start fits (round10 G.2)", {
  withr::local_pdf(NULL)  # round15 0.6: draw to a null device, not Rplots.pdf
  rlang::check_installed("ggplot2")
  m1 <- fit_evzinb_fast(bootstrap = FALSE)
  p1 <- plot(m1, type = "trace")
  expect_s3_class(p1, "ggplot")

  d <- genevzinb2_factor()
  m5 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + g, data = d, bootstrap = FALSE, verbose = FALSE,
    control = .ascent_control(n_starts = 5, start_jitter = 0.5)
  )))
  p5 <- plot(m5, type = "trace")
  expect_s3_class(p5, "ggplot")
  # multi-start data includes every start plus the "best" overlay
  expect_true(nrow(p5$data) > nrow(p1$data))
})

# --- G.3: per-bootstrap convergence detail --------------------------------

test_that("n_em_steps/c_converged/c_warmup_capped are stored on every bootstrap replicate (round10 G.3)", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  for (b in m$bootstraps) {
    if (inherits(b, "try-error")) next
    expect_true(is.numeric(b$n_em_steps) && b$n_em_steps > 0)
    expect_true(is.logical(b$c_converged))
    expect_true(is.logical(b$c_warmup_capped))
  }

  mi <- fit_evinb_fast(n_bootstraps = 5)
  for (b in mi$bootstraps) {
    if (inherits(b, "try-error")) next
    expect_true(is.numeric(b$n_em_steps) && b$n_em_steps > 0)
  }
})

test_that("failed_bootstraps() surfaces not_converged replicates (round10 G.3)", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  # Inject a replicate that "ran" but didn't converge, without being an
  # error or flagged degenerate.
  b1 <- m$bootstraps[[1]]
  b1$converge <- FALSE
  b1$degenerate <- FALSE
  b1$n_em_steps <- 3L
  b1$c_converged <- FALSE
  b1$c_warmup_capped <- TRUE
  m$bootstraps[[1]] <- b1

  fb <- failed_bootstraps(m)
  expect_true("not_converged" %in% fb$type)
  row <- fb[fb$type == "not_converged", ]
  expect_equal(unname(row$n_em_steps), 3L)
  expect_false(row$c_converged)
  expect_true(row$c_warmup_capped)
})

test_that("glance() reports median_boot_em_steps / n_boot_c_capped (round10 G.3)", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  g <- glance(m)
  expect_true(is.numeric(g$median_boot_em_steps) && g$median_boot_em_steps > 0)
  expect_true(is.numeric(g$n_boot_c_capped) && g$n_boot_c_capped >= 0)

  m0 <- fit_evzinb_fast(bootstrap = FALSE)
  g0 <- glance(m0)
  expect_true(is.na(g0$median_boot_em_steps))
  expect_true(is.na(g0$n_boot_c_capped))
})

# --- G.4: check_evinf() ----------------------------------------------------

test_that("check_evinf() returns a classed tibble with sensible statuses (round10 G.4)", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  cc <- check_evinf(m)
  expect_s3_class(cc, "evinf_check")
  expect_true(all(c("check", "status", "detail") %in% names(cc)))
  expect_true(all(cc$status %in% c("ok", "note", "warning")))
  expect_true(all(c(
    "EM converged", "C_EV profile converged (convergence phase)",
    "C_EV profile converged (warm-up phase)", "C_EV on candidate-grid boundary",
    "Fitted Pareto shape (alpha_pl) not collapsed", "Bootstrap replicates usable"
  ) %in% cc$check))
  expect_output(print(cc), "evinf diagnostic report")
})

test_that("check_evinf() adds a start-agreement row only when n_starts > 1 (round10 G.4)", {
  m1 <- fit_evzinb_fast(bootstrap = FALSE)
  expect_false("Multiple starts agree" %in% check_evinf(m1)$check)

  d <- genevzinb2_factor()
  m5 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + g, data = d, bootstrap = FALSE, verbose = FALSE,
    control = .ascent_control(n_starts = 5, start_jitter = 0.5)
  )))
  expect_true("Multiple starts agree" %in% check_evinf(m5)$check)
})

test_that("check_evinf() adds an OOB-fraction row only for the block schemes (round10 G.4)", {
  m_iid <- fit_evzinb_fast(n_bootstraps = 3)
  expect_false("Out-of-bag fraction (block scheme)" %in% check_evinf(m_iid)$check)

  genevzinb2 <- evinf_fixture_data("genevzinb2")
  d <- genevzinb2
  d$id <- rep(1:10, each = 10)
  d$tm <- rep(1:10, times = 10)
  m_block <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2, data = d, block = id, time = tm, bootstrap_scheme = "moving_block",
    n_bootstraps = 3, boot_seed = 1, multicore = FALSE, verbose = FALSE,
    control = .ascent_control(c.lim = c(50, 1000), init.C = 200)
  )))
  expect_true("Out-of-bag fraction (block scheme)" %in% check_evinf(m_block)$check)
})

test_that("check_evinf() rejects a non-evinf object", {
  expect_error(check_evinf(list()), "fitted evzinb / evinb")
})

# round11 C2: the tests above only ever see a healthy fit (every status "ok"
# or "note"); trip each "warning"-capable check directly by mutating the
# fields check_evinf() reads, so the branch that actually reports "warning"
# is exercised at least once per check.
test_that("check_evinf() reports 'warning' for EM non-convergence", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  m$converge <- FALSE
  cc <- check_evinf(m)
  expect_equal(cc$status[cc$check == "EM converged"], "warning")
})

test_that("check_evinf() reports 'warning' when the C_EV profile did not converge", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  m$c_converged <- FALSE
  cc <- check_evinf(m)
  expect_equal(cc$status[cc$check == "C_EV profile converged (convergence phase)"], "warning")
})

test_that("check_evinf() reports 'warning' when C_EV sits on a candidate-grid boundary", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  m$coef$C <- min(m$c_profile$c)
  cc <- check_evinf(m)
  expect_equal(cc$status[cc$check == "C_EV on candidate-grid boundary"], "warning")
})

test_that("check_evinf() reports 'warning' when the fitted Pareto shape has collapsed", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  m$fitted$alpha.pl[1] <- 1e-20
  cc <- check_evinf(m)
  expect_equal(cc$status[cc$check == "Fitted Pareto shape (alpha_pl) not collapsed"], "warning")
})

test_that("check_evinf() reports 'note' (not 'ok') when a bootstrap replicate is unusable", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  m$bootstraps[[1]] <- try(stop("boom"), silent = TRUE)
  cc <- check_evinf(m)
  expect_equal(cc$status[cc$check == "Bootstrap replicates usable"], "note")
})

test_that("check_evinf() reads a degenerate share as a thin tail sample (round13c C)", {
  m <- fit_evzinb_fast(n_bootstraps = 5)
  for (i in 1:3) {
    m$bootstraps[[i]]$degenerate <- TRUE
    m$bootstraps[[i]]$degenerate_reason <- "injected for test"
  }
  detail <- function(x) {
    cc <- check_evinf(x)
    cc$detail[cc$check == "Bootstrap replicates usable"]
  }
  expect_match(detail(m), "thin tail sample", fixed = TRUE)

  # an erroring replicate alone says nothing about the tail
  m_err <- fit_evzinb_fast(n_bootstraps = 5)
  m_err$bootstraps[[1]] <- try(stop("boom"), silent = TRUE)
  expect_no_match(detail(m_err), "thin tail", fixed = TRUE)
})

test_that("check_evinf()'s boundary row suggests c_search = \"profile\" (round13d B2)", {
  row <- function(m) {
    cc <- check_evinf(m)
    cc[cc$check == "C_EV on candidate-grid boundary", ]
  }
  m <- fit_evzinb_fast(n_bootstraps = 4)
  m$coef$C <- stats::median(m$c_profile$c)

  # Inside the range, no replicate on a boundary: ok, no suggestion.
  m$n_c_on_boundary <- 0L
  r <- row(m)
  expect_equal(r$status, "ok")
  expect_false(grepl("c_search", r$detail))

  # One replicate of 4 (25%, not more): still ok.
  m$n_c_on_boundary <- 1L
  expect_equal(row(m)$status, "ok")

  # Two of 4 (more than 25%): a note suggesting c_search = "profile".
  m$n_c_on_boundary <- 2L
  r <- row(m)
  expect_equal(r$status, "note")
  expect_match(r$detail, "2 of 4 bootstrap replicates landed on a boundary", fixed = TRUE)
  expect_match(r$detail, "c_search = \"profile\"", fixed = TRUE)
  expect_match(r$detail, "wider c.lim", fixed = TRUE)

  # Full sample on the boundary: the existing warning, now with the suggestion.
  m$coef$C <- min(m$c_profile$c)
  r <- row(m)
  expect_equal(r$status, "warning")
  expect_match(r$detail, "c_search = \"profile\"", fixed = TRUE)

  # A fit that already used c_search = "profile" is pointed at c.lim only.
  m$control$c_search <- "profile"
  r <- row(m)
  expect_false(grepl("c_search", r$detail))
  expect_match(r$detail, "wider c.lim", fixed = TRUE)
})

test_that("check_evinf()'s boundary row counts replicates on their window's edge (round13e B5)", {
  row <- function(m) {
    cc <- check_evinf(m)
    cc[cc$check == "C_EV on candidate-grid boundary", ]
  }
  m <- fit_evzinb_fast(n_bootstraps = 4)
  m$coef$C <- stats::median(m$c_profile$c)
  m$n_c_on_boundary <- 0L
  m$control$c_search <- "profile"
  win <- function(m, edges) {
    for (i in seq_along(m$bootstraps)) {
      C <- m$bootstraps[[i]]$coef$C
      m$bootstraps[[i]]$c_window <- if (edges[i]) c(C, C + 10) else c(C - 10, C + 10)
    }
    m
  }
  # One of 4 on the edge (25%, not more): ok, with the count.
  r <- row(win(m, c(TRUE, FALSE, FALSE, FALSE)))
  expect_equal(r$status, "ok")
  expect_match(r$detail, "1 of 4 bootstrap replicates' C_EV lies on the edge of its search window.",
               fixed = TRUE)
  # Two of 4: a note pointing at the window.
  r <- row(win(m, c(TRUE, TRUE, FALSE, FALSE)))
  expect_equal(r$status, "note")
  expect_match(r$detail, "c_boot_search = \"ascent\"", fixed = TRUE)
  # Replicates without a window (the ascent) add nothing.
  expect_no_match(row(m)$detail, "search window", fixed = TRUE)
})

test_that("a verbose profile fit says how many candidates and fits it will run (round13e B5)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  msgs <- character(0)
  withCallingHandlers(
    utils::capture.output(evzinb(y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE,
                                 verbose = TRUE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  hit <- grep("profiling C_EV over", msgs, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "over 9 candidates in [30, 173]: about 17 fixed-C_EV fits, on 1 worker.",
               fixed = TRUE)
  # A long sequential search gets the future::plan() hint.
  ctl <- .ascent_control(c_search = "profile", c.lim = c(1, 1e4))
  ctl$c.lim <- c(1, 1e4)
  y <- c(seq_len(300), rep(0, 50))
  expect_message(evinf:::evinf_profile_message(y, ctl), "future::plan")
  # Not verbose: no message.
  msgs <- character(0)
  withCallingHandlers(
    suppressWarnings(evzinb(y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("profiling C_EV", msgs)))
})

# round13h C1: the message was given before the search and always named the
# plan's workers, even when round13g C1 then ran the search in this process.
test_that("a verbose profile fit says where its search actually ran (round13h C1)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  verbose_msgs <- function(control) {
    msgs <- character(0)
    withCallingHandlers(
      utils::capture.output(suppressWarnings(evzinb(
        y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE, verbose = TRUE,
        control = control
      ))),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    grep("profiling C_EV over", msgs, value = TRUE)
  }
  # A plan with 4 workers (mocked; the plan stays sequential, so no workers
  # start). The genevzinb2 ascent takes a few ms: the search runs here.
  # round14 0.1: the per-future overhead is mocked too. Measured on the
  # sequential plan it is one timer tick, so whether the ascent counted as
  # quick depended on the runner's speed (the n_starts = 2 case below failed
  # on the Windows runner); at 50 ms, a multisession plan's order, the
  # threshold is 15 * 50 ms = 0.75 s, far above genevzinb2's ascent.
  local_mocked_bindings(nbrOfWorkers = function(...) 4L, .package = "future")
  local_mocked_bindings(evinf_future_overhead = function() 0.05)
  hit <- verbose_msgs(evinf_control())
  expect_length(hit, 1L)
  expect_match(hit, "fixed-C_EV fits, in this process, not on the plan's 4 workers",
               fixed = TRUE)
  expect_no_match(hit, "on 4 workers", fixed = TRUE)
  # With the threshold at 0 the search goes to the workers, and says so.
  hit <- verbose_msgs(evinf_control(c_profile_parallel_min = 0))
  expect_match(hit, "fixed-C_EV fits, on 4 workers.", fixed = TRUE)
  # n_starts > 1 announces once, from the default start's search.
  hit <- verbose_msgs(evinf_control(n_starts = 2))
  expect_length(hit, 1L)
  expect_match(hit, "in this process", fixed = TRUE)
})
