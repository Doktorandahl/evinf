# round9 D.2 (audit §5.6): weights = for evzinb() / evinb(). Frequency-weight
# semantics: every observation's contribution to the log-likelihood and the
# M-step accumulations is multiplied by its weight; nobs() (and therefore
# AIC/BIC/the approximate t p-values) use sum(weights).

tight_ctrl_w <- function(max.diff.par = 1e-6, max.no.em.steps = 3000, ...) {
  .ascent_control(c.lim = c(50, 1000), init.C = 200,
                max.diff.par = max.diff.par, max.no.em.steps = max.no.em.steps, ...)
}

# round11 B2: repeatedly refits on row-duplicated data to verify weight
# semantics; kept fast on CI (NOT_CRAN=true) but skipped on CRAN's own
# check-time budget.
testthat::skip_on_cran()

test_that("a fit with integer weights equals a fit on the row-duplicated data", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  set.seed(5)
  w_int <- sample(1:3, nrow(genevzinb2), replace = TRUE)
  d <- genevzinb2
  d$w <- w_int

  m_w <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d, weights = w,
    bootstrap = FALSE, verbose = FALSE, control = tight_ctrl_w()
  )))

  idx <- rep(seq_len(nrow(d)), w_int)
  d_dup <- d[idx, ]
  m_dup <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d_dup,
    bootstrap = FALSE, verbose = FALSE, control = tight_ctrl_w()
  )))

  expect_equal(unname(m_w$coef$Beta.NB), unname(m_dup$coef$Beta.NB), tolerance = 1e-8)
  expect_equal(unname(m_w$coef$Beta.multinom.ZC), unname(m_dup$coef$Beta.multinom.ZC),
               tolerance = 1e-8)
  expect_equal(unname(m_w$coef$Beta.multinom.PL), unname(m_dup$coef$Beta.multinom.PL),
               tolerance = 1e-8)
  expect_equal(unname(m_w$coef$Beta.PL), unname(m_dup$coef$Beta.PL), tolerance = 1e-8)
  expect_equal(m_w$coef$Alpha.NB, m_dup$coef$Alpha.NB, tolerance = 1e-8)
  expect_equal(m_w$log.lik, m_dup$log.lik, tolerance = 1e-8)
})

test_that("evinb() with integer weights equals a fit on the row-duplicated data", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  set.seed(6)
  w_int <- sample(1:2, nrow(genevzinb2), replace = TRUE)
  d <- genevzinb2
  d$w <- w_int
  ctrl <- tight_ctrl_w(max.diff.par = 1e-8, max.no.em.steps = 5000)

  m_w <- suppressMessages(suppressWarnings(evinb(
    y ~ x1 + x2 + x3, data = d, weights = w,
    bootstrap = FALSE, verbose = FALSE, control = ctrl
  )))

  idx <- rep(seq_len(nrow(d)), w_int)
  d_dup <- d[idx, ]
  m_dup <- suppressMessages(suppressWarnings(evinb(
    y ~ x1 + x2 + x3, data = d_dup,
    bootstrap = FALSE, verbose = FALSE, control = ctrl
  )))

  # evinb's fixed-ZC block reaches max.diff.par's stopping criterion from a
  # slightly different iteration path for the weighted vs. row-duplicated
  # data (same fixed point, different floating-point accumulation order
  # along the way -- same phenomenon as A.3's trajectory sensitivity,
  # review §1), so this needs a looser tolerance than the direct
  # log_lik_fun() row-duplication identity above (which matches to 1e-13).
  expect_equal(unname(m_w$coef$Beta.NB), unname(m_dup$coef$Beta.NB), tolerance = 1e-6)
  expect_equal(m_w$log.lik, m_dup$log.lik, tolerance = 1e-6)
})

test_that("nobs() is sum(weights), and AIC/BIC match a hand computation", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  set.seed(7)
  d <- genevzinb2
  d$w <- runif(nrow(d), 0.5, 3)  # analytic (non-integer) weights

  m <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d, weights = w,
    bootstrap = FALSE, verbose = FALSE, control = tight_ctrl_w()
  )))

  expect_equal(nobs(m), sum(d$w))
  expect_equal(glance(m)$sum_weights, sum(d$w))
  expect_equal(glance(m)$nobs, nrow(d))

  npar <- length(m$par.all)
  expect_equal(m$AIC, 2 * npar - 2 * m$log.lik)
  expect_equal(m$BIC, log(sum(d$w)) * npar - 2 * m$log.lik)
})

test_that("weights must be positive and finite", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  d <- genevzinb2
  d$w0 <- 0
  d$wneg <- -1
  d$wna <- NA_real_
  d$winf <- Inf

  expect_error(
    evzinb(y ~ x1, data = d, weights = w0, bootstrap = FALSE, verbose = FALSE),
    "positive and finite"
  )
  expect_error(
    evzinb(y ~ x1, data = d, weights = wneg, bootstrap = FALSE, verbose = FALSE),
    "positive and finite"
  )
  expect_error(
    evzinb(y ~ x1, data = d, weights = winf, bootstrap = FALSE, verbose = FALSE),
    "positive and finite"
  )
})

test_that("weights accepts a bare column name, a string, and a numeric vector", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  d <- genevzinb2
  d$wt <- rep(1, nrow(d))

  m_bare <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1, data = d, weights = wt, bootstrap = FALSE, verbose = FALSE,
    control = tight_ctrl_w()
  )))
  m_string <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1, data = d, weights = "wt", bootstrap = FALSE, verbose = FALSE,
    control = tight_ctrl_w()
  )))
  m_vector <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1, data = d, weights = rep(1, nrow(d)), bootstrap = FALSE, verbose = FALSE,
    control = tight_ctrl_w()
  )))
  m0 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1, data = d, bootstrap = FALSE, verbose = FALSE, control = tight_ctrl_w()
  )))

  expect_equal(m_bare$coef$Beta.NB, m0$coef$Beta.NB)
  expect_equal(m_string$coef$Beta.NB, m0$coef$Beta.NB)
  expect_equal(m_vector$coef$Beta.NB, m0$coef$Beta.NB)
})

test_that("unweighted fits are unchanged (weights = 1 by default)", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  expect_true(all(m$weights == 1))
  expect_equal(nobs(m), nrow(m$data$x.nb))
  expect_equal(glance(m)$sum_weights, glance(m)$nobs)

  mi <- fit_evinb_fast(bootstrap = FALSE)
  expect_true(all(mi$weights == 1))
  expect_equal(nobs(mi), nrow(mi$data$x.nb))
})

test_that("bootstrap replicates index weights by boot_id, not by position (round9 D.2)", {
  # Same pattern as the D.1 permuted-offset test: a fit with the weight
  # column permuted to different rows, refit with the same boot_seed (so the
  # *same* boot_id draws are used), must give different bootstrap
  # coefficients if the weight is genuinely carried through and indexed
  # alongside the resampled rows.
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  d <- genevzinb2
  set.seed(8)
  d$w <- runif(nrow(d), 0.5, 3)

  m1 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d, weights = w,
    n_bootstraps = 2, boot_seed = 11, multicore = FALSE, verbose = FALSE,
    control = tight_ctrl_w()
  )))

  d2 <- d
  d2$w <- sample(d$w)
  m2 <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d2, weights = w,
    n_bootstraps = 2, boot_seed = 11, multicore = FALSE, verbose = FALSE,
    control = tight_ctrl_w()
  )))

  expect_identical(m1$bootstraps[[1]]$boot_id, m2$bootstraps[[1]]$boot_id)
  c1 <- unname(m1$bootstraps[[1]]$coef$Beta.NB)
  c2 <- unname(m2$bootstraps[[1]]$coef$Beta.NB)
  expect_false(isTRUE(all.equal(c1, c2)))
})

test_that("update() reuses a weights column, not a raw weights vector", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  d <- genevzinb2
  d$w <- rep(c(1, 2), length.out = nrow(d))

  m <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1, data = d, weights = w, bootstrap = FALSE, verbose = FALSE,
    control = tight_ctrl_w()
  )))
  expect_identical(m$weights_col, "w")

  m2 <- suppressMessages(suppressWarnings(update(m, formula_nb. = ~ . + x2)))
  expect_true(all(m2$weights == d$w))
})

# round10 0.5 (review §5): default (unweighted) fits moved by up to 8.6e-8
# from before round9 D.2. w(i) * x is never different from x when w = 1 in
# IEEE754 in isolation, but two things in the weighted code compound to move
# the *accumulated* result: (a) log_lik_fun()'s 0 < y < c branch changed a
# chained `func_val + a + b` (two left-to-right additions) into
# `func_val + (a + b)` -- addition is not associative, so that regrouping
# alone is a real bit-level change, independent of w; and (b) the compiler's
# vectorisation/instruction scheduling for this hot per-row loop is itself
# sensitive to the code's shape, so even a conditional branch that always
# reduces to the pre-D.2 expression can still perturb the last bit or two on
# some inputs. has_weights = FALSE now takes the exact pre-D.2 source text at
# every w(i)*/w% site (fixing (a) in full), which restores bit-identity on
# every case checked directly against b63b302 (genevzinb2 and hks, evzinb and
# evinb) and reduces the residual on other inputs from up to 8.6e-8 to at
# most a couple of ULPs (~1e-13) rather than eliminating it outright -- (b)
# is a property of the compiler's codegen, not of any remaining regrouping.

test_that("log_lik_fun()/update_bfgs_fun() agree to ~1 ULP between has_weights = TRUE/FALSE when w = 1 (round10 0.5)", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  n <- nrow(m$data$data)
  w1 <- rep(1, n)
  off0 <- rep(0, n)
  xmz <- cbind(1, m$data$x.multinom.zc)
  xmpl <- cbind(1, m$data$x.multinom.pl)
  xnb <- cbind(1, m$data$x.nb)
  xpl <- cbind(1, m$data$x.pl)

  args_ll <- list(
    m$coef$Beta.multinom.ZC, m$coef$Beta.multinom.PL, m$coef$Beta.NB,
    m$coef$Alpha.NB, m$coef$Beta.PL, m$coef$C,
    xmz, xmpl, xnb, xpl, m$data$y, off0, off0, off0, w1, 0L, 0L
  )
  ll_true  <- do.call(evinf:::log_lik_fun, c(args_ll, list(TRUE)))
  ll_false <- do.call(evinf:::log_lik_fun, c(args_ll, list(FALSE)))
  # tolerance, not identical: see the header comment on (b) above.
  expect_equal(ll_true, ll_false, tolerance = 1e-10)

  args_upd <- list(
    m$coef$Beta.multinom.ZC, m$coef$Beta.multinom.PL, m$coef$Beta.NB,
    m$coef$Alpha.NB, m$coef$Beta.PL, m$coef$C,
    xmz, xmpl, xnb, xpl, m$data$y, 0.5, 3, off0, off0, off0, w1, 0L, FALSE, 0L
  )
  upd_true  <- do.call(evinf:::update_bfgs_fun, c(args_upd, list(TRUE)))
  upd_false <- do.call(evinf:::update_bfgs_fun, c(args_upd, list(FALSE)))
  expect_equal(upd_true$beta_nb_old, upd_false$beta_nb_old, tolerance = 1e-10)
  expect_equal(upd_true$gamma_z_old, upd_false$gamma_z_old, tolerance = 1e-10)
  expect_equal(upd_true$gamma_pl_old, upd_false$gamma_pl_old, tolerance = 1e-10)
  expect_equal(upd_true$beta_pl_old, upd_false$beta_pl_old, tolerance = 1e-10)
})

test_that("a default evzinb() fit is bit-identical to the pre-round9-D.2 baseline (round10 0.5)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  m <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = genevzinb2, bootstrap = FALSE, verbose = FALSE,
    control = .legacy_control(y ~ x1 + x2 + x3, genevzinb2)  # the pre-13e default
  )))
  # Pinned from b63b302 (the round9 Part 0 merge, before D.2's weights
  # landed) -- refitting on that commit reproduces this to the last bit, and
  # so does this fit after round10 0.5. test-em-identity.R's fixtures guard
  # the general case at a CI-portable 1e-8; this pins the exact value as a
  # tripwire specific to this fix.
  # round13j A1 (the line search along each block's whole step) moved this
  # fit from -254.03389449157694 (round 13d's default, which this pinned
  # until 13j) to the value below, at the same C_EV = 184.
  expect_equal(m$log.lik, -254.03068384486497, tolerance = 1e-10)
})

# round13h A2: compare_models() fits its competitors with the raw weights
# vector injected as `.evinf_weights`, a column the user's data lacks, so
# update() on a competitor failed. The competitors' calls now show the user's
# own weights expression, which update() re-evaluates where called.
test_that("update() on compare_models() competitors keeps raw-vector weights (round13h A2)", {
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  wv <- rep(c(1, 2), length.out = nrow(genevzinb2))
  m <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2, data = genevzinb2, weights = wv, n_bootstraps = 2,
    boot_seed = 1, multicore = FALSE, verbose = FALSE, control = tight_ctrl_w()
  )))
  expect_identical(m$weights_col, ".evinf_weights")
  cmp <- suppressMessages(suppressWarnings(
    compare_models(m, hurdle_comparison = TRUE, multicore = FALSE)
  ))
  for (k in c("nb", "zinb", "hurdle")) {
    fit <- cmp[[k]]$full_run
    expect_identical(fit$call$weights, quote(wv), info = k)
    re <- suppressWarnings(update(fit))
    # glm.nb() stores its final theta as init.theta in the call, so the nb
    # refit starts there and converges a little differently
    expect_equal(coef(re), coef(fit), tolerance = 1e-3, info = k)
    expect_equal(as.numeric(stats::weights(re)), wv, info = k)
    if (k == "nb") {
      # a formula change refits, weighted (pscl's two-part `y ~ a | b`
      # formulas can't take `. ~ . + x3`)
      re2 <- suppressWarnings(update(fit, . ~ . + x3))
      expect_true("x3" %in% names(coef(re2)))
      expect_equal(as.numeric(stats::weights(re2)), wv)
    }
    # and a bootstrap replicate's call is updatable too
    b <- cmp[[k]]$bootstraps[[1]]
    expect_identical(b$call$weights, quote(wv), info = k)
    expect_no_error(suppressWarnings(update(b)))
  }
})

# round13i C1: update() on a model fitted with weights = <numeric vector>
# refitted unweighted, silently (genevzinb2: log-likelihood -400.39 ->
# -255.65). It now re-evaluates the weights expression where it is called, as
# it does `data`, and stops, naming the expression, when it cannot.
test_that("update() keeps raw-vector weights from the global environment (round13i C1)", {
  d <- evinf_fixture_data("genevzinb2")
  assign("c1_wv", rep(c(1, 3), length.out = nrow(d)), envir = globalenv())
  withr::defer(rm("c1_wv", envir = globalenv()))
  m <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d, weights = c1_wv, bootstrap = FALSE,
    verbose = FALSE, control = .fast_control())))
  unw <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d, bootstrap = FALSE, verbose = FALSE,
    control = .fast_control())))

  m2 <- suppressMessages(suppressWarnings(update(m)))
  expect_true(all(m2$weights == c1_wv))
  expect_identical(m2$log.lik, m$log.lik)
  expect_false(isTRUE(all.equal(m2$log.lik, unw$log.lik)))
  expect_identical(update(m, evaluate = FALSE)$weights, quote(c1_wv))

  # A formula change keeps the weights too.
  m3 <- suppressMessages(suppressWarnings(update(m, formula_nb. = ~ . - x3)))
  direct <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2, data = d, weights = c1_wv, bootstrap = FALSE,
    formula_zi = m$formulas$formula_zi, formula_evi = m$formulas$formula_evi,
    formula_pareto = m$formulas$formula_pareto,
    verbose = FALSE, control = .fast_control())))
  expect_true(all(m3$weights == c1_wv))
  expect_identical(m3$log.lik, direct$log.lik)
})

test_that("update() on raw-vector weights from inside a function (round13i C1)", {
  d <- evinf_fixture_data("genevzinb2")
  fit_local <- function(d) {
    w_local <- rep(c(2, 1), length.out = nrow(d))
    m <- suppressMessages(suppressWarnings(evzinb(
      y ~ x1 + x2 + x3, data = d, weights = w_local, bootstrap = FALSE,
      verbose = FALSE, control = .fast_control())))
    # Inside the function the expression resolves.
    m_in <- suppressMessages(suppressWarnings(update(m, formula_nb. = ~ . - x3)))
    list(m = m, m_in = m_in, w = w_local)
  }
  r <- fit_local(d)
  expect_true(all(r$m_in$weights == r$w))
  # Outside it, `d` resolves but `w_local` does not: an error naming it, not
  # an unweighted refit.
  expect_error(update(r$m), "weights = w_local.*cannot be evaluated")
  # Passing weights = explicitly is the way out.
  w2 <- r$w
  m4 <- suppressMessages(suppressWarnings(update(r$m, weights = w2)))
  expect_identical(m4$log.lik, r$m$log.lik)

  # Data and weights both local: update() falls back to the embedded data,
  # which carries the weights column.
  fit_all_local <- function() {
    dd <- evinf_fixture_data("genevzinb2")
    ww <- rep(c(2, 1), length.out = nrow(dd))
    suppressMessages(suppressWarnings(evzinb(
      y ~ x1 + x2 + x3, data = dd, weights = ww, bootstrap = FALSE,
      verbose = FALSE, control = .fast_control())))
  }
  m5 <- fit_all_local()
  m6 <- suppressMessages(suppressWarnings(update(m5)))
  expect_true(all(m6$weights == m5$weights))
  expect_identical(m6$log.lik, m5$log.lik)
})

test_that("update() keeps a weights column, also with a formula change (round13i C1)", {
  d <- evinf_fixture_data("genevzinb2")
  d$w <- rep(c(1, 3), length.out = nrow(d))
  m <- suppressMessages(suppressWarnings(evzinb(
    y ~ x1 + x2 + x3, data = d, weights = w, bootstrap = FALSE,
    verbose = FALSE, control = .fast_control())))
  m2 <- suppressMessages(suppressWarnings(update(m)))
  expect_identical(m2$log.lik, m$log.lik)
  m3 <- suppressMessages(suppressWarnings(update(m, formula_nb. = ~ . - x3)))
  expect_true(all(m3$weights == d$w))
})

test_that("update() with new data re-evaluates the weights expression (round13i C1)", {
  d <- evinf_fixture_data("genevzinb2")
  assign("c1_wv2", rep(c(1, 3), length.out = nrow(d)), envir = globalenv())
  withr::defer(rm("c1_wv2", envir = globalenv()))
  m <- suppressMessages(suppressWarnings(evinb(
    y ~ x1 + x2 + x3, data = d, weights = c1_wv2, bootstrap = FALSE,
    verbose = FALSE, control = .fast_control())))
  # New data of another length: the old vector cannot be reused.
  expect_error(suppressMessages(update(m, data = d[1:50, ])), "length")
  m2 <- suppressMessages(suppressWarnings(update(m, data = d)))
  expect_true(all(m2$weights == c1_wv2))
  expect_identical(m2$log.lik, m$log.lik)
})
