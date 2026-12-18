# round15b Part D: the gpd C_EV search paths no test reached in round 15
# (evinf_profile_add_point(), the Pareto anchor's failure return) and two
# uncovered methods (update.evinb()'s formula_scale.; print()'s floor note is
# tested in test-gpd-bounds.R).

gpd <- evinf_family(ev = "gpd")
g2_gpd <- function(..., fn = evinf::evzinb, control = evinf_control(c.lim = c(50, 1000))) {
  suppressWarnings(fn(.rehome_default_formula(y ~ x1), data = evinf_fixture_data("genevzinb2"),
                      family = gpd, bootstrap = FALSE, control = control, ...))
}

test_that("evinf_profile_add_point() adds a missing C_EV in order (round15b D1)", {
  prof <- data.frame(c = c(50, 100, 200), loglik = c(-300, -290, -295), converged = TRUE,
                     min_alpha_pl = 1, n_ge_C = c(30L, 20L, 10L), capped = FALSE,
                     abandoned = FALSE)
  y <- c(rep(0, 10), 60, 120, 150, 210, 300)
  fit <- list(par.mat = list(C = 150, Beta.PL = c(0.5, 0.1)), log.lik = -280,
              converge = TRUE, x.pl = matrix(c(-1, 0, 1, rep(0, 12)), ncol = 1))
  out <- evinf:::evinf_profile_add_point(prof, fit, y)
  expect_identical(out$c, c(50, 100, 150, 200))
  r <- out[out$c == 150, ]
  expect_identical(r$loglik, -280)
  expect_true(r$converged)
  expect_identical(r$n_ge_C, sum(y >= 150))
  expect_equal(r$min_alpha_pl, exp(0.5 - 0.1))
  expect_false(r$capped)
  expect_identical(names(out), names(prof))
  expect_identical(out$c[which.max(out$loglik)], 150)
})

test_that("a final C_EV missing from the stored profile is added, and is its argmax (round15b D1)", {
  # The search is mocked to profile a single C_EV, 190; the final ascent
  # from there moves C_EV to 170, so the final fit's C_EV is not in the
  # stored profile until evinf_profile_add_point() adds it.
  local_mocked_bindings(
    evinf_profile_search_full = function(y, x.obj, ini.val, control, fixed_zc, family,
                                         cand, model = "evzinb", announce = NULL) {
      list(evinf:::evinf_fit_at_c(cand[which.min(abs(cand - 190))], y, x.obj, ini.val, evinf:::evinf_inner_control(control),
                          fixed_zc, family))
    }
  )
  m <- suppressMessages(g2_gpd())
  p <- m$c_profile
  expect_identical(nrow(p), 2L)
  expect_true(190 %in% p$c)
  expect_false(m$coef$C == 190)
  expect_true(m$coef$C %in% p$c)
  expect_false(is.unsorted(p$c))
  expect_identical(p$c[which.max(p$loglik)], m$coef$C)
  expect_identical(p$loglik[p$c == m$coef$C], m$log.lik)
})

test_that("a failed Pareto anchor is recorded and announced; the search completes (round15b D2)", {
  real <- evinf:::evinf_ascent_quiet
  local_mocked_bindings(
    evinf_ascent_quiet = function(y, x.obj, ini.val, control, model, family) {
      if (isTRUE(control$fix_scale)) stop("mocked: the Pareto anchor's ascent failed")
      real(y, x.obj, ini.val, control, model, family)
    }
  )
  expect_message(m <- g2_gpd(verbose = TRUE), "the Pareto anchor of the gpd C_EV search")
  expect_true(m$pareto_anchor_failed)
  expect_null(m$c_profile_pareto)
  expect_true(is.finite(m$log.lik))
  expect_identical(m$c_profile$c[which.max(m$c_profile$loglik)], m$coef$C)
  # Not verbose: recorded, not announced.
  expect_no_message(m2 <- g2_gpd(verbose = FALSE), message = "Pareto anchor")
  expect_true(m2$pareto_anchor_failed)
})

test_that("a gpd fit whose anchor succeeds records nothing (round15b D2)", {
  m <- suppressMessages(g2_gpd())
  expect_null(m$pareto_anchor_failed)
  expect_false(is.null(m$c_profile_pareto))
  # Neither does a Pareto fit.
  p <- suppressMessages(evzinb(.rehome_default_formula(y ~ x1), data = evinf_fixture_data("genevzinb2"),
                               bootstrap = FALSE, control = evinf_control(c.lim = c(50, 1000))))
  expect_null(p$pareto_anchor_failed)
})

test_that("update.evinb() takes formula_scale. (round15b D3)", {
  m <- suppressMessages(g2_gpd(fn = evinf::evinb, formula_scale = ~ x2,
                               control = .fast_control()))
  expect_s3_class(m, "evinb")
  expect_identical(names(m$coef$Beta.Scale), c("(Intercept)", "x2"))
  u <- suppressMessages(update(m, formula_scale. = ~ . - x2))
  expect_s3_class(u, "evinb")
  expect_identical(names(u$coef$Beta.Scale), "(Intercept)")
  expect_identical(u$family$ev, "gpd")
  u2 <- update(m, formula_scale. = ~ . + x1, evaluate = FALSE)
  expect_identical(attr(stats::terms(u2$formula_scale), "term.labels"), c("x2", "x1"))
  p <- suppressMessages(evinb(.rehome_default_formula(y ~ x1), data = evinf_fixture_data("genevzinb2"),
                              bootstrap = FALSE, control = .fast_control()))
  expect_error(update(p, formula_scale. = ~ x2), "needs an evinf_family")
})
