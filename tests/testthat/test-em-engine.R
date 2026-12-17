# round13j A1: update_bfgs_fun() returns, for every block, the step from the
# old point (the sum of its Newton sub-steps), so em_step()'s line search
# theta_old + eta * change runs along the direction actually taken, and
# eta = 1 is the C++ endpoint. Until 13j it returned the last sub-step only,
# and on hks the search ran against the update: eta = -1, the edge of
# eta.int, on every searched early step.

a1_hks_design <- function() {
  d <- stats::na.omit(evinf::hks[, c("osvAll", "troopLag", "lntpop", "brv_AllLag_log")])
  X <- as.matrix(d[, c("troopLag", "lntpop", "brv_AllLag_log")])
  n <- nrow(d)
  list(y = d$osvAll,
       x.obj = list(X.multinom.ZC = X, X.multinom.PL = X, X.NB = X, X.PL = X,
                    offset.nb = rep(0, n), offset.zc = rep(0, n),
                    offset.pl_mult = rep(0, n), weights = rep(1, n),
                    has_weights = FALSE))
}

test_that("every block's change is the step from the old point (round13j A1)", {
  h <- a1_hks_design()
  ext <- evinf:::em_extend_design(h$x.obj, length(h$y))
  st <- readRDS(test_path("fixtures", "em_step_lowering.rds"))
  p <- st$par
  for (par in list(p, list(Beta.multinom.ZC = rep(0, 4), Beta.multinom.PL = rep(0, 4),
                           Beta.NB = rep(0, 4), Alpha.NB = 0.01,
                           Beta.PL = rep(0, 4), C = 98))) {
    step <- evinf:::em_step(h$y, ext, par, st$control)
    u <- step$upd_obj
    expect_equal(as.numeric(u$change_nb_bfgs),
                 c(u$beta_nb_old - par$Beta.NB, u$alpha_nb_old - par$Alpha.NB),
                 tolerance = 1e-12)
    expect_equal(as.numeric(u$change_pl_bfgs), as.numeric(u$beta_pl_old - par$Beta.PL),
                 tolerance = 1e-12)
    expect_equal(as.numeric(u$change_mult_z_bfgs),
                 as.numeric(u$gamma_z_old - par$Beta.multinom.ZC), tolerance = 1e-12)
    expect_equal(as.numeric(u$change_mult_pl_bfgs),
                 as.numeric(u$gamma_pl_old - par$Beta.multinom.PL), tolerance = 1e-12)
    # The guards of round13i C2 still hold.
    expect_gte(step$log_lik, u$func_val_before_bfgs - 1e-8 * abs(u$func_val_before_bfgs))
  }
})

test_that("the line search is no longer pinned at the edge of eta.int (round13j A1)", {
  skip_on_cran()
  # hks, c.lim = c(50, 200), init.C = 98, the ascent from the default start
  # (13i section 5 C2). Before: 9 of the first 20 EM steps line-searched the
  # NB block, all 9 at eta = -1, and the fit took 242 EM steps. After: 1,
  # and 36 steps to the same maximum (C_EV = 98, -6107.8).
  etas <- list()
  ns <- asNamespace("evinf")
  orig <- ns$em_step
  local_mocked_bindings(em_step = function(...) {
    s <- orig(...)
    etas[[length(etas) + 1L]] <<- s$eta
    s
  })
  m <- suppressWarnings(suppressMessages(evzinb(
    osvAll ~ troopLag + lntpop + brv_AllLag_log, data = hks, bootstrap = FALSE,
    control = evinf_control(c_search = "ascent", c.lim = c(50, 200), init.C = 98)
  )))
  E <- do.call(rbind, etas)
  early <- E[seq_len(min(20L, nrow(E))), , drop = FALSE]
  at_edge <- sum(abs(early) > 0.99, na.rm = TRUE)
  expect_lte(at_edge, 1L)
  expect_lt(nrow(E), 100L)
  expect_equal(unname(coef(m)["c_ev"]), 98)
  expect_gt(as.numeric(logLik(m)), -6108)
})

test_that("the profile search never ends below its own ascent (round13j A2)", {
  skip_on_cran()
  data(sim_evzinb, package = "evinf", envir = environment())
  # Poisson sim_evzinb: the refinement chain profiled the ascent's C_EV = 5
  # from a coarse neighbour and reached -2479.196, below the ascent's
  # -2479.058; the search kept that fit, as the ascent's C_EV counted as
  # already profiled (13i C3).
  ctl <- function(...) evinf_control(...)
  fit <- function(control) suppressWarnings(suppressMessages(evzinb(
    y ~ x1 + x2 + x3, data = sim_evzinb, family = "poisson", bootstrap = FALSE,
    control = control)))
  prof <- fit(ctl())
  asc <- fit(ctl(c_search = "ascent", c.lim = prof$control$c.lim))
  expect_gte(as.numeric(logLik(prof)), as.numeric(logLik(asc)) - 1e-6)
  cp <- c_profile(prof)
  at <- cp$loglik[cp$c == coef(asc)[["c_ev"]]]
  expect_gte(max(at), as.numeric(logLik(asc)) - 1e-6)
})

test_that("a failed ascent from the default start restarts the search from a GLM start (round13j A3)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  f3 <- osvAll ~ troopLag + lntpop + brv_AllLag_log
  # Before round13j A1 the ascent in c(80, 120) climbed a ridge from the
  # default start and stopped at max.no.em.steps: C_EV = 80, -17947.9
  # (fixture). The profile search warm-started from it ended at C_EV = 80,
  # -11814.5, unflagged (13i section 7.2). A1 removed the ridge; this test
  # hands the search that ridge as its ascent.
  ridge <- readRDS(test_path("fixtures", "hks_ridge_80_120.rds"))
  ns <- asNamespace("evinf")
  orig <- ns$evinf_ascent_quiet
  starts <- list()
  local_mocked_bindings(evinf_ascent_quiet = function(y, x.obj, ini.val, ...) {
    starts[[length(starts) + 1L]] <<- ini.val
    if (length(starts) == 1L) {
      return(list(par.mat = ridge$par.mat, log.lik = ridge$log.lik, converge = FALSE,
                  degenerate = TRUE,
                  degenerate_reason = "EM did not converge within max.no.em.steps (500) at C_EV = 80"))
    }
    orig(y, x.obj, ini.val, ...)
  })
  m <- suppressWarnings(suppressMessages(evzinb(
    f3, data = hks, bootstrap = FALSE, control = evinf_control(c.lim = c(80, 120)))))
  expect_identical(m$c_search_start, "glm")
  expect_gte(length(starts), 2L)
  # The second ascent starts from the NB GLM's count coefficients.
  expect_false(all(starts[[2]]$Beta.NB == 0))
  expect_equal(unname(coef(m)["c_ev"]), 98)
  expect_gt(as.numeric(logLik(m)), -6108)
  expect_false(isTRUE(m$degenerate))
})

test_that("hks in c.lim = c(80, 120) reaches C_EV = 98 or is flagged (round13j A3)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  m <- suppressWarnings(suppressMessages(evzinb(
    osvAll ~ troopLag + lntpop + brv_AllLag_log, data = hks, bootstrap = FALSE,
    control = evinf_control(c.lim = c(80, 120)))))
  ok <- isTRUE(unname(coef(m)["c_ev"]) == 98) && as.numeric(logLik(m)) > -6108
  expect_true(ok || isTRUE(m$degenerate))
  expect_true(ok)
})

test_that("evinf_glm_start() fits the count block only", {
  data(sim_evzinb, package = "evinf", envir = environment())
  X <- as.matrix(sim_evzinb[, c("x1", "x2", "x3")])
  n <- nrow(X)
  x.obj <- list(X.multinom.ZC = X, X.multinom.PL = X, X.NB = X, X.PL = X)
  ini <- list(Beta.multinom.ZC = rep(0, 4), Beta.multinom.PL = rep(0, 4),
              Beta.NB = rep(0, 4), Alpha.NB = 0.01, Beta.PL = rep(0, 4), C = 50)
  g <- evinf:::evinf_glm_start(sim_evzinb$y, x.obj, ini)
  ref <- suppressWarnings(MASS::glm.nb(y ~ x1 + x2 + x3, data = sim_evzinb[sim_evzinb$y > 0 & sim_evzinb$y < 50, ],
                                       control = glm.control(maxit = 10)))
  expect_equal(g$Beta.NB, unname(coef(ref)), tolerance = 1e-6)
  expect_equal(g$Alpha.NB, 1 / ref$theta, tolerance = 1e-6)
  expect_identical(g[c("Beta.multinom.ZC", "Beta.multinom.PL", "Beta.PL", "C")],
                   ini[c("Beta.multinom.ZC", "Beta.multinom.PL", "Beta.PL", "C")])
  gp <- evinf:::evinf_glm_start(sim_evzinb$y, x.obj, ini, evinf_family(count = "poisson"))
  expect_equal(gp$Alpha.NB, 0.01)
  # evinb(): no zero state, so the zeros stay in the GLM.
  gi <- evinf:::evinf_glm_start(sim_evzinb$y, x.obj, ini, model = "evinb")
  refi <- suppressWarnings(MASS::glm.nb(y ~ x1 + x2 + x3, data = sim_evzinb[sim_evzinb$y < 50, ],
                                        control = glm.control(maxit = 10)))
  expect_equal(gi$Beta.NB, unname(coef(refi)), tolerance = 1e-6)
  expect_true(evinf:::evinf_is_default_start(ini))
  expect_false(evinf:::evinf_is_default_start(g))
  ini_evinb <- ini
  ini_evinb$Beta.multinom.ZC[1] <- -100
  expect_false(evinf:::evinf_is_default_start(ini_evinb))
  expect_true(evinf:::evinf_is_default_start(ini_evinb, "evinb"))
})
