# Round 5 Part C / round 6 Part A: degenerate bootstrap replicates
# (evinf_control(alpha_floor =, coef_limit =)).

# Build a real bootstrapped fit and mutate individual replicates in place, so
# each degeneracy criterion can be exercised without needing a pathological
# dataset.
fit_with_boots <- function(...) {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  suppressWarnings(suppressMessages(evinf::evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2,
    control = .ascent_control(c.lim = c(50, 1000), init.C = 200),
    bootstrap = TRUE, n_bootstraps = 6, boot_seed = 123, multicore = FALSE,
    verbose = FALSE, ...)))
}

test_that("non-convergence and oversized coefficients flag a replicate (round 6)", {
  m <- fit_with_boots()
  reflag <- function(b) evinf:::evinf_flag_degenerate(
    b, m$data$x.pl[b$boot_id, , drop = FALSE], m$control)

  nc <- reflag(within(m$bootstraps[[1]], converge <- FALSE))
  expect_true(nc$degenerate)
  expect_match(nc$degenerate_reason, "did not converge")

  big <- m$bootstraps[[2]]
  big$coef$Beta.NB[["x1"]] <- 80
  big <- reflag(big)
  expect_true(big$degenerate)
  expect_match(big$degenerate_reason, "x1 = 80 in Beta.NB exceeds coef_limit")

  nab <- m$bootstraps[[3]]
  nab$coef$Alpha.NB <- Inf
  nab <- reflag(nab)
  expect_true(nab$degenerate)
  expect_match(nab$degenerate_reason, "non-finite coefficient in Alpha.NB")

  # convergence is checked before coefficients
  both <- m$bootstraps[[4]]
  both$converge <- FALSE
  both$coef$Beta.PL[[1]] <- 999
  expect_match(reflag(both)$degenerate_reason, "did not converge")
})

test_that("injected degenerate replicates flow through the accessors (round 6)", {
  m <- fit_with_boots()
  m$bootstraps[[1]]$converge <- FALSE
  m$bootstraps[[2]]$coef$Beta.NB[["x1"]] <- 80
  m$bootstraps <- lapply(m$bootstraps, function(b)
    evinf:::evinf_flag_degenerate(b, m$data$x.pl[b$boot_id, , drop = FALSE],
                                  m$control))

  fb <- failed_bootstraps(m)
  expect_setequal(fb$id[fb$type == "degenerate"], c("bootstrap_1", "bootstrap_2"))
  expect_match(fb$message[fb$id == "bootstrap_1"], "did not converge")

  expect_equal(glance(m)$n_degenerate_bootstraps, 2L)
  expect_equal(glance(m)$n_bootstraps, 4L)

  n_drop <- nrow(suppressWarnings(coefficient_extractor(m, "all")))
  n_keep <- nrow(suppressWarnings(
    coefficient_extractor(m, "all", exclude_degenerate = FALSE)))
  expect_equal(n_keep - n_drop, 2L * 4L)  # 2 replicates x 4 components

  # vcov() / confint() / tidy() all shift when the two replicates re-enter
  v_drop <- suppressWarnings(vcov(m))
  v_keep <- suppressWarnings(vcov(m, exclude_degenerate = FALSE))
  expect_false(isTRUE(all.equal(v_drop, v_keep)))
  td_keep <- suppressWarnings(tidy(m, exclude_degenerate = FALSE, standard_error = TRUE))
  td_drop <- suppressWarnings(tidy(m, standard_error = TRUE))
  expect_true(all(is.finite(td_drop$std.error)))
  expect_false(isTRUE(all.equal(td_keep$std.error, td_drop$std.error)))
})

test_that("C_EV on a candidate-grid endpoint is counted and warned, not excluded (round 6)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  # a candidate grid with only two observed values ({170, 173}, ~85th pctile):
  # every replicate's C_EV is then necessarily on an endpoint.
  ctl <- .ascent_control(c.lim = c(170, 173), init.C = 170)
  # audit0.10 §3.3 (F.3): the warning now names the endpoint(s) hit and the
  # per-endpoint counts (e.g. "the upper candidate endpoint (173) in 3 and
  # the lower endpoint (170) in 1"), rather than just a bare total.
  expect_warning(
    m <- suppressMessages(evinf::evzinb(
      y ~ x1 + x2 + x3, data = genevzinb2, control = ctl,
      bootstrap = TRUE, n_bootstraps = 4, boot_seed = 1, multicore = FALSE,
      verbose = FALSE)),
    "C_EV equalled"
  )
  n_ok <- sum(!vapply(m$bootstraps, inherits, logical(1), "try-error"))
  expect_equal(m$n_c_on_boundary, n_ok)
  expect_equal(glance(m)$n_c_on_boundary, m$n_c_on_boundary)
  # informational, not degeneracy
  expect_equal(sum(vapply(m$bootstraps, function(b) isTRUE(b$degenerate),
                          logical(1))), 0L)
  expect_output(print(m), "boundary of the candidate range")
})

test_that("the boundary warning names both endpoints and their counts when both are hit (audit0.10 §3.3, F.3)", {
  full_run <- list(control = list(c.lim = c(170, 173)),
                   data = list(y = c(170, 171, 172, 173)))
  boots <- list(
    list(coef = list(C = 173)),
    list(coef = list(C = 173)),
    list(coef = list(C = 173)),
    list(coef = list(C = 170)),
    list(coef = list(C = 171.5))  # not a boundary value
  )
  expect_warning(
    n <- evinf:::evinf_warn_c_boundary(full_run, boots),
    "C_EV equalled the upper candidate endpoint \\(173\\) in 3 and the lower endpoint \\(170\\) in 1 of 5 bootstrap replicates"
  )
  expect_equal(n, 4L)

  # only one endpoint hit -> only that clause appears
  boots_lower_only <- list(list(coef = list(C = 170)), list(coef = list(C = 171.5)))
  expect_warning(
    evinf:::evinf_warn_c_boundary(full_run, boots_lower_only),
    "^C_EV equalled the lower endpoint \\(170\\) in 1 of 2 bootstrap replicates"
  )

  # no boundary hits -> no warning, count 0
  boots_none <- list(list(coef = list(C = 171.5)))
  expect_no_warning(n0 <- evinf:::evinf_warn_c_boundary(full_run, boots_none))
  expect_equal(n0, 0L)
})


test_that("alpha_floor flags replicates and every summary drops them by default", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  # an absurdly high floor forces (almost) every replicate to be degenerate,
  # regardless of the data (1e6 is a stress value, not realistic), so the plumbing is exercised deterministically.
  ctl <- .ascent_control(c.lim = c(50, 1000), init.C = 200, alpha_floor = 1e6)
  m <- suppressWarnings(suppressMessages(evinf::evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, control = ctl,
    bootstrap = TRUE, n_bootstraps = 5, boot_seed = 123, multicore = FALSE,
    verbose = FALSE)))

  flags <- vapply(m$bootstraps, function(b) isTRUE(b$degenerate), logical(1))
  expect_true(all(flags))
  expect_true(all(vapply(m$bootstraps, function(b)
    grepl("alpha_floor", b$degenerate_reason), logical(1))))

  # failed_bootstraps(): type column, all "degenerate"
  fb <- failed_bootstraps(m)
  # round10 G.3 added n_em_steps/c_converged/c_warmup_capped columns.
  expect_named(fb, c("id", "type", "message", "n_em_steps", "c_converged",
                     "c_warmup_capped"))
  expect_equal(nrow(fb), 5L)
  expect_true(all(fb$type == "degenerate"))

  # glance(): counted, and n_bootstraps is the usable count (0 here)
  g <- glance(m)
  expect_equal(g$n_degenerate_bootstraps, 5L)
  expect_equal(g$n_bootstraps, 0L)

  # bootstrap summaries refuse / empty by default, work with exclude_degenerate
  expect_error(suppressWarnings(vcov(m)), "usable bootstrap")
  expect_true(is.matrix(suppressWarnings(vcov(m, exclude_degenerate = FALSE))))
  ce_all  <- suppressWarnings(coefficient_extractor(m, "all"))
  ce_keep <- suppressWarnings(coefficient_extractor(m, "all", exclude_degenerate = FALSE))
  expect_equal(nrow(ce_all), 0L)
  expect_gt(nrow(ce_keep), 0L)
})

test_that("the default alpha_floor leaves well-behaved fits alone", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  m <- suppressWarnings(suppressMessages(evinf::evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2,
    control = .ascent_control(c.lim = c(50, 1000), init.C = 200),
    bootstrap = TRUE, n_bootstraps = 5, boot_seed = 123, multicore = FALSE,
    verbose = FALSE)))
  n_deg <- sum(vapply(m$bootstraps, function(b) isTRUE(b$degenerate), logical(1)))
  expect_equal(n_deg, 0L)
  expect_equal(glance(m)$n_degenerate_bootstraps, 0L)
  expect_equal(nrow(failed_bootstraps(m)), 0L)
})

test_that("a control from an older evinf (no alpha_floor / coef_limit) still validates", {
  ctl <- evinf::evinf_control()
  ctl$alpha_floor <- NULL
  ctl$coef_limit <- NULL
  ctl <- evinf:::validate_evinf_control(ctl)
  expect_equal(ctl$alpha_floor, 0.001)
  expect_equal(ctl$coef_limit, 50)
})

.nonfinite_data <- function() {
  # test-hurdle's plain NB data: no extreme tail.
  set.seed(99)
  n <- 400
  x1 <- rnorm(n)
  y <- rnbinom(n, mu = exp(1.2 + 0.3 * x1), size = 1 / 0.5)
  data.frame(y = y, x1 = x1)
}

test_that("on data with no extreme tail the ascent no longer steps the dispersion below zero (round13i C2)", {
  # Until round 13i the warm-up stepped the NB dispersion below zero here, the
  # log-likelihood was NaN at every candidate, and the fit kept its starting
  # values (log-likelihood -1463.3). A step that makes the log-likelihood NaN
  # lowers it, and em_step() no longer takes one.
  d <- .nonfinite_data()
  f <- y ~ x1
  environment(f) <- globalenv()
  m <- suppressMessages(evzinb(f, data = d, n_bootstraps = 6, boot_seed = 1,
                               verbose = FALSE,
                               control = .ascent_control(c_boot_search = "ascent")))
  expect_false(isTRUE(m$c_profile_nonfinite))
  expect_false(isTRUE(m$degenerate))
  expect_true(m$converge)
  expect_gt(m$coef$Alpha.NB, 0)
  expect_gt(m$log.lik, -1000)
  # No replicate steps the dispersion below zero either. (Since round13j's
  # tighter default tolerance, some replicates on these data, which have no
  # extreme-value state to find, reach max.no.em.steps and are flagged for
  # that instead.)
  expect_false(any(vapply(m$bootstraps, function(b) {
    isTRUE(b$c_profile_nonfinite) || identical(b$degenerate_reason, evinf:::evinf_nonfinite_reason)
  }, logical(1))))
})

test_that("the ascent keeps its starting values and flags the fit when every C_EV is non-finite (round13f C1)", {
  # Since round 13i no EM step makes the log-likelihood non-finite, so the
  # path is forced: every fixed-C fit returns a negative NB dispersion, as
  # the warm-up used to on these data, and the log-likelihood is NaN at
  # every candidate. It used to stop with an error.
  d <- .nonfinite_data()
  f <- y ~ x1
  environment(f) <- globalenv()
  real_fixed_c <- em_fit_fixed_c
  local_mocked_bindings(em_fit_fixed_c = function(...) {
    est <- real_fixed_c(...)
    est$par.mat$Alpha.NB <- -0.5
    est
  })
  expect_warning(
    m <- suppressMessages(evzinb(f, data = d, n_bootstraps = 6, boot_seed = 1,
                                 verbose = FALSE, multicore = FALSE,
                                 control = .ascent_control(c_boot_search = "ascent"))),
    "NaN or infinite at every C_EV candidate"
  )
  # The full sample: its starting values, flagged.
  expect_true(isTRUE(m$c_profile_nonfinite))
  expect_true(isTRUE(m$degenerate))
  expect_match(m$degenerate_reason, "starting values kept")
  expect_false(m$converge)
  expect_equal(unname(m$coef$Beta.NB), c(0, 0))
  expect_equal(m$coef$C, m$control$init.C)
  expect_true(is.finite(m$log.lik))
  # The replicates: no errors; one that fails the same way is degenerate with
  # that reason, and keeps its starting values.
  expect_false(any(vapply(m$bootstraps, inherits, logical(1), "try-error")))
  bad <- Filter(function(b) isTRUE(b$c_profile_nonfinite), m$bootstraps)
  expect_gt(length(bad), 0L)
  for (b in bad) {
    expect_true(b$degenerate)
    expect_match(b$degenerate_reason, "starting values kept")
  }
})

test_that("the default profile search fits data with no extreme tail (round13f C1)", {
  d <- .nonfinite_data()
  f <- y ~ x1
  environment(f) <- globalenv()
  m_pro <- suppressMessages(suppressWarnings(evzinb(f, data = d, bootstrap = FALSE,
                                                    verbose = FALSE)))
  expect_true(is.finite(m_pro$log.lik))
  expect_null(m_pro$c_profile_nonfinite)
})
