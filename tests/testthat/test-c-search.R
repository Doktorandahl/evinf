# Round 13d: the exact C_EV profile and evinf_control(c_search = "profile").

test_that("c_profile_full() returns the exact profile over the candidates (round13d A1)", {
  m <- fit_evzinb_fast(bootstrap = FALSE)
  cand <- c(153, 170, m$coef$C)
  prof <- evinf:::c_profile_full(m, candidates = cand)
  expect_named(prof, c("C", "loglik", "converged", "min_alpha_pl", "n_ge_C"))
  expect_equal(prof$C, sort(unique(cand)))
  expect_equal(prof$n_ge_C, vapply(prof$C, function(C) sum(m$data$y >= C), integer(1)))
  # Warm-started from the fit's own estimates, the EM at the fitted C_EV can
  # only climb from the fit's log-likelihood.
  expect_gte(prof$loglik[prof$C == m$coef$C], m$log.lik - 1e-3)
  # The default candidates include the fit's own c.lim grid.
  def <- evinf:::evinf_profile_candidates(m$data$y, m$control$c.lim)
  expect_true(m$coef$C %in% def)
  expect_true(all(evinf:::evinf_wide_c_candidates(m$data$y) %in% def))
})
