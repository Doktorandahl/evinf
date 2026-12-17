# round13j B: the EM's stopping rule. Until 13j the fixed-C EM stopped when
# the largest absolute parameter change of a step fell below 0.01. Bootstrap
# replicates start at the full-sample estimates, so in the slowly converging
# zero- and extreme-value-state directions they stopped before moving far
# enough, and their spread was 76-92% of the estimator's (65-79% at
# n = 3000). The default is now 1e-3 (dev/round13j, Part B).

conv_design <- function() {
  X <- as.matrix(sim_evzinb[, c("x1", "x2", "x3")])
  list(y = sim_evzinb$y,
       x.obj = list(X.multinom.ZC = X, X.multinom.PL = X, X.NB = X, X.PL = X),
       ini = list(Beta.multinom.ZC = rep(0, 4), Beta.multinom.PL = rep(0, 4),
                  Beta.NB = rep(0, 4), Alpha.NB = 0.01, Beta.PL = rep(0, 4), C = 50))
}
conv_flat <- function(p) c(p$Beta.multinom.ZC, p$Beta.multinom.PL, p$Beta.NB, p$Alpha.NB, p$Beta.PL)

test_that("evinf_control() has the round13j convergence defaults", {
  ctl <- evinf_control()
  expect_identical(ctl$max.diff.par, 1e-3)
  expect_identical(ctl$convergence, "param_abs")
  expect_identical(ctl$loglik_rel_tol, 1e-8)
  expect_identical(evinf_control(convergence = "loglik_rel")$convergence, "loglik_rel")
  expect_error(evinf_control(convergence = "scaled"))
  expect_error(evinf_control(loglik_rel_tol = 0), "loglik_rel_tol")
  # A control object saved before 13j keeps its own rule and tolerance.
  old <- evinf_control(max.diff.par = 0.01)
  old$convergence <- NULL
  old$loglik_rel_tol <- NULL
  v <- evinf:::validate_evinf_control(old)
  expect_identical(v$convergence, "param_abs")
  expect_identical(v$max.diff.par, 0.01)
})

test_that("the default rule stops where it should (round13j B)", {
  data(sim_evzinb, package = "evinf", envir = environment())
  h <- conv_design()
  # The optimum at C_EV = 50, from the default start, at max.diff.par = 1e-8
  # (638 EM steps; fixture).
  opt <- readRDS(test_path("fixtures", "em_optimum_sim_c50.rds"))
  diffs <- numeric(0)
  ns <- asNamespace("evinf")
  orig <- ns$em_step
  local_mocked_bindings(em_step = function(...) {
    s <- orig(...)
    diffs[length(diffs) + 1L] <<- s$max_abs_par_diff
    s
  })
  fit <- function(control) {
    diffs <<- numeric(0)
    out <- NULL
    utils::capture.output(out <- evinf:::em_fit_fixed_c(h$y, h$x.obj, h$ini, control))
    out
  }
  f <- fit(evinf_control())
  expect_true(f$converge)
  # It stops at the first step whose largest change is at most 1e-3.
  n <- length(diffs)
  expect_lte(diffs[n], 1e-3)
  expect_true(all(diffs[-n] > 1e-3))
  # ... which is close to the optimum. Under the old default (0.01) the
  # fit stopped after 26 steps, 0.23 from it and 0.56 below it in
  # log-likelihood; now after 84, 0.03 and 0.008.
  expect_lt(max(abs(conv_flat(f$par.mat) - opt$par)), 0.05)
  expect_lt(opt$ll - f$log.lik, 0.02)
  expect_gte(opt$ll - f$log.lik, -1e-6)
  # "loglik_rel" also waits for the log-likelihood to settle.
  g <- fit(evinf_control(convergence = "loglik_rel"))
  expect_true(g$converge)
  ll <- g$log.lik.vec
  m <- length(ll)
  expect_lt(abs(ll[m] - ll[m - 1]) / (abs(ll[m]) + 1), 1e-8)
  expect_lte(diffs[length(diffs)], 1e-3)
  expect_lte(opt$ll - g$log.lik, opt$ll - f$log.lik)
})

test_that("a replicate reaches the optimum of a cold, tightly converged fit (round13j B)", {
  skip_on_cran()
  form <- y ~ x1 + x2 + x3 + offset(log(exposure))
  fitc <- function(d, ...) suppressWarnings(suppressMessages(evzinb(
    form, data = d, bootstrap = FALSE, formula_zi = ~ x2, formula_evi = ~ x1 + x3,
    formula_pareto = ~ x1 + x2, control = evinf_control(...))))
  d <- evinf_bench_data(1000, seed = 7, scenario = "example")
  m <- fitc(d)
  m$bootstraps <- list()
  m$boot_seeds <- NULL
  m <- suppressMessages(add_bootstraps(m, 3, boot_seed = 11, multicore = FALSE))
  comps <- evinf:::evinf_components(m)
  for (b in m$bootstraps) {
    # The same resample, fitted from the default start with the default
    # profile search, to 1e-6.
    cold <- fitc(d[b$boot_id, ], max.diff.par = 1e-6, max.no.em.steps = 20000)
    cb <- evinf:::evinf_flatten_coef(b$coef, comps)
    k <- setdiff(names(coef(cold)), "c_ev")
    expect_equal(unname(cb["c_ev"]), unname(coef(cold)["c_ev"]))
    # Before 13j: 0.05-0.09 apart, 0.08-0.19 below in log-likelihood.
    expect_lt(max(abs(cb[k] - coef(cold)[k])), 0.05)
    expect_lt(as.numeric(logLik(cold)) - b$log.lik, 0.05)
    expect_false(isTRUE(b$degenerate))
  }
})

test_that("replicates rarely reach the step cap (round13j B)", {
  skip_on_cran()
  # Part B: 1 of 10,000 replicates of the base design reached
  # max.no.em.steps (500) and was flagged degenerate; none of 5,000 at
  # n = 3000 or 10,000 with a 10% EV share. Here: 40 replicates.
  d <- evinf_bench_data(1000, seed = 2, scenario = "example")
  m <- suppressWarnings(suppressMessages(evzinb(
    y ~ x1 + x2 + x3 + offset(log(exposure)), data = d, n_bootstraps = 40,
    boot_seed = 2, multicore = FALSE, formula_zi = ~ x2,
    formula_evi = ~ x1 + x3, formula_pareto = ~ x1 + x2)))
  capped <- vapply(m$bootstraps, function(b) {
    grepl("max.no.em.steps", b$degenerate_reason %||% "") || !isTRUE(b$converge)
  }, logical(1))
  expect_identical(sum(capped), 0L)
})
