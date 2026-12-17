# round13i C2: the C_EV ascent on hks with a narrow c.lim (13h §7.2). The
# per-step trace (dev/round13i) showed no C_EV update and no warm-up step
# lowering the log-likelihood; the fits did not "collapse" from -6108 but
# climbed from the default starting values (about -40000) and stopped short:
#   * c(80, 120), c(70, 130), c(90, 110): on a ridge (count_troopLag near 6)
#     at the step cap, until max.no.em.steps -- silently;
#   * c(50, 200), init.C = 98: Alpha.NB pushed to its positivity bound, where
#     the bound held the whole NB step back and the EM declared convergence
#     at -17315 (C_EV = 50);
#   * and, rarely, the four block steps together lowered the log-likelihood
#     (by at most 0.23).

hks_design <- function() {
  d <- stats::na.omit(evinf::hks[, c("osvAll", "troopLag", "lntpop", "brv_AllLag_log")])
  X <- as.matrix(d[, c("troopLag", "lntpop", "brv_AllLag_log")])
  n <- nrow(d)
  list(y = d$osvAll,
       x.obj = list(X.multinom.ZC = X, X.multinom.PL = X, X.NB = X, X.PL = X,
                    offset.nb = rep(0, n), offset.zc = rep(0, n),
                    offset.pl_mult = rep(0, n), weights = rep(1, n),
                    has_weights = FALSE))
}

test_that("an EM step never lowers the log-likelihood (round13i C2)", {
  data(hks, package = "evinf", envir = environment())
  # The state before the first lowering step of the hks c(20, 300) ascent:
  # the joint step went from -16942.88 to -16942.98.
  st <- readRDS(test_path("fixtures", "em_step_lowering.rds"))
  h <- hks_design()
  ext <- evinf:::em_extend_design(h$x.obj, length(h$y))
  step <- evinf:::em_step(h$y, ext, st$par, st$control)
  before <- step$upd_obj$func_val_before_bfgs
  expect_equal(before, st$before, tolerance = 1e-8)
  expect_gte(step$log_lik, before)
  # log_lik is the log-likelihood at the returned parameters.
  expect_equal(step$log_lik, evinf:::evinf_loglik_at(h$y, h$x.obj, step$par, evinf_family()),
               tolerance = 1e-10)
})

test_that("evinf_step_lowers() allows rounding only", {
  expect_false(evinf:::evinf_step_lowers(-100, -100))
  expect_false(evinf:::evinf_step_lowers(-100, -100 - 1e-9))
  expect_true(evinf:::evinf_step_lowers(-100, -100.001))
  expect_true(evinf:::evinf_step_lowers(-100, NaN))
  expect_false(evinf:::evinf_step_lowers(NaN, -100))
})

test_that("the ascent no longer stalls at the NB dispersion bound (round13i C2)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  # Before: C_EV = 50, log-likelihood -17315.43, "converged". The profile
  # search's maximum in c(50, 200) is C_EV = 98, -6107.7.
  m <- suppressMessages(evzinb(
    osvAll ~ troopLag + lntpop + brv_AllLag_log, data = hks, bootstrap = FALSE,
    control = evinf_control(c_search = "ascent", c.lim = c(50, 200), init.C = 98)
  ))
  expect_true(m$converge)
  expect_null(m$degenerate)
  expect_equal(unname(coef(m)["c_ev"]), 98)
  expect_gt(as.numeric(logLik(m)), -6108)
})

test_that("a full-sample fit stopped by max.no.em.steps warns and is flagged (round13i C2)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  # c(80, 120): the ridge. max.no.em.steps = 60 keeps the test quick; the
  # default 500 stops the same way, at about -17950.
  expect_warning(
    m <- suppressMessages(evzinb(
      osvAll ~ troopLag + lntpop + brv_AllLag_log, data = hks, bootstrap = FALSE,
      control = evinf_control(c_search = "ascent", c.lim = c(80, 120),
                              max.no.em.steps = 60)
    )),
    "did not converge within max.no.em.steps \\(60\\).*flagged degenerate"
  )
  expect_false(m$converge)
  expect_true(m$degenerate)
  expect_match(m$degenerate_reason, "max.no.em.steps")
  # It still ends above its starting values: no step lowered it.
  ll <- m$log.lik.vec.all
  expect_true(all(diff(ll) >= -1e-8 * abs(ll)[-1]))
  chk <- check_evinf(m)
  expect_equal(chk$status[chk$check == "EM converged"], "warning")
  expect_match(chk$detail[chk$check == "EM converged"], "flagged degenerate")
})

test_that("a fit that ends below its starting log-likelihood is flagged (round13i C2)", {
  data(sim_evzinb, package = "evinf", envir = environment())
  m0 <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
                                bootstrap = FALSE,
                                control = evinf_control(c_search = "ascent")))
  cf <- m0$coef
  # Start at the maximum (C_EV = 50) but search only c(150, 5000): every
  # candidate is worse than the start, so the fit must end below it.
  ctrl <- evinf_control(
    c_search = "ascent", c.lim = c(150, 5000), max.no.em.steps = 30,
    init.Beta.multinom.ZC = as.numeric(cf$Beta.multinom.ZC),
    init.Beta.multinom.PL = as.numeric(cf$Beta.multinom.PL),
    init.Beta.NB = as.numeric(cf$Beta.NB), init.Beta.PL = as.numeric(cf$Beta.PL),
    init.Alpha.NB = cf$Alpha.NB, init.C = cf$C
  )
  expect_warning(
    m <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
                                 bootstrap = FALSE, control = ctrl)),
    "below .* at the starting values"
  )
  expect_true(m$degenerate)
  expect_true(m$ll_below_start)
  expect_lt(as.numeric(logLik(m)), as.numeric(logLik(m0)))
  # A bootstrap replicate that does the same is dropped as degenerate, with
  # em_fit()'s reason.
  b <- evinf:::evinf_flag_degenerate(
    list(coef = m$coef, converge = TRUE, c_converged = TRUE,
         ll_below_start = TRUE, degenerate_reason = m$degenerate_reason),
    m$data$x.pl, m$control)
  expect_true(b$degenerate)
  expect_match(b$degenerate_reason, "starting values")
})
