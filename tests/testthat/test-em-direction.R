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
