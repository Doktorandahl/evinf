# round15 0.2 (D14): the scale of an ev = "gpd" fit as C_EV moves. Every
# place that carries parameters from one C_EV to another -- the profile
# screen, the ascent's C_EV update, the warm starts of the profile search --
# weighs kappa / C_EV held against kappa held, and a gpd profile search is
# anchored at the Pareto ascent's C_EV.

gpd <- evinf_family(ev = "gpd")

gpd_fit_cs <- function(data, formula = y ~ x1 + x2 + x3, ..., control = evinf_control(),
                       family = gpd) {
  suppressWarnings(suppressMessages(
    evzinb(formula, data = data, family = family, bootstrap = FALSE, ..., control = control)
  ))
}

# A gpd fit's estimates, design and data, as the C_EV update sees them.
gpd_state <- function(m, d) {
  list(y = m$data$y, x = evinf:::evinf_object_xobj(m), par = m$coef)
}

test_that("evinf_shift_scale() keeps every observation's kappa (round15 0.2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- gpd_fit_cs(g2, formula_scale = ~ x1)
  s <- gpd_state(m)
  ext <- evinf:::em_extend_design(s$x, length(s$y))
  kappa <- function(p) p$C * evinf:::evinf_kappa_ratio(ext, p$Beta.Scale)
  to <- s$par$C * 0.7
  p2 <- evinf:::evinf_shift_scale(s$par, s$par$C, to, s$x)
  expect_identical(p2$C, to)
  expect_equal(kappa(p2), kappa(s$par), tolerance = 1e-14)
  # Only the intercept moves, by log(C_from / C_to).
  expect_identical(p2$Beta.Scale[-1], s$par$Beta.Scale[-1])
  expect_identical(p2$Beta.Scale[[1]], s$par$Beta.Scale[[1]] + log(s$par$C / to))
  # The extended design works as well as the design list.
  expect_identical(evinf:::evinf_shift_scale(s$par, s$par$C, to, ext), p2)
  # Without an intercept column the absolute convention is unavailable.
  no_int <- list(sc = matrix(c(0.5, 2, 3), ncol = 1), offset_sc = c(0, 0, 0))
  expect_identical(evinf:::evinf_scale_intercept(no_int), 0L)
  session <- evinf:::.evinf_session
  session$scale_shift_msg <- NULL
  expect_message(
    expect_null(evinf:::evinf_shift_scale(list(Beta.Scale = 1, C = 5), 5, 4, no_int)),
    "no intercept column"
  )
  # Once per session.
  expect_silent(evinf:::evinf_shift_scale(list(Beta.Scale = 1, C = 5), 5, 4, no_int))
})

test_that("the absolute-kappa profile equals log_lik_fun() at each shifted point (round15 0.2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- gpd_fit_cs(g2, formula_scale = ~ x1)
  s <- gpd_state(m)
  cand <- c(50, 58, 74, 153, 170, 190)
  ctl <- evinf_control(kappa_ceiling = Inf, kappa_floor = 1e-3)
  ll <- evinf:::evinf_profile_abs(s$y, s$x, s$par, cand, gpd, ctl)
  ref <- vapply(cand, function(C) {
    evinf:::evinf_loglik_at(s$y, s$x, evinf:::evinf_shift_scale(s$par, s$par$C, C, s$x), gpd)
  }, numeric(1))
  expect_identical(ll, ref)
  # At the fit's own C_EV the two conventions are the same point.
  rel <- evinf:::em_profile_c(s$y, s$x, s$par, cand, family = gpd)
  k <- which(cand == s$par$C)
  expect_identical(ll[k], rel$profile$loglik[k])
  # A shift that leaves [kappa_floor, kappa_ceiling] is not a candidate.
  ll_c <- evinf:::evinf_profile_abs(s$y, s$x, s$par, cand, gpd,
                                    evinf_control(kappa_ceiling = 2))
  ext <- evinf:::em_extend_design(s$x, length(s$y))
  t_max <- max(log(evinf:::evinf_kappa_ratio(ext, s$par$Beta.Scale)))
  expect_true(all(ll_c[t_max + log(s$par$C / cand) > log(2)] == -Inf))
})

test_that("the ascent's C_EV update takes the better convention and never lowers the log-likelihood (round15 0.2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- gpd_fit_cs(g2, formula_scale = ~ x1)
  s <- gpd_state(m)
  cand <- evinf:::em_c_candidates(s$y, c(40, 400), FALSE)
  ctl <- evinf_control()
  ll0 <- evinf:::evinf_loglik_at(s$y, s$x, s$par, gpd)
  for (C0 in c(58, 74, 153, 190)) {
    # Parameters fitted at s$par$C, moved to C0 with kappa / C_EV held: a
    # point of the kind the ascent's C_EV update starts from.
    p <- s$par
    p$C <- C0
    rel <- evinf:::em_profile_c(s$y, s$x, p, cand, family = gpd, keep_c = C0)
    upd <- evinf:::evinf_c_update_both(rel, s$y, s$x, p, cand, gpd, ctl)
    abs_ll <- evinf:::evinf_profile_abs(s$y, s$x, p, cand, gpd, ctl)
    expect_identical(upd$loglik, pmax(rel$profile$loglik, abs_ll))
    expect_identical(upd$c_hat, cand[which.max(upd$loglik)])
    # The returned parameters, at c_hat, attain the update's maximum ...
    p_new <- upd$par
    p_new$C <- upd$c_hat
    ll_new <- evinf:::evinf_loglik_at(s$y, s$x, p_new, gpd)
    expect_equal(ll_new, max(upd$loglik), tolerance = 1e-12)
    # ... which is never below the value at the current C_EV.
    expect_gte(ll_new, evinf:::evinf_loglik_at(s$y, s$x, p, gpd) - 1e-9)
  }
  # For ev = "pareto", under fix_scale and with the internal flag off, the
  # update is round 14's alone.
  expect_false(evinf:::evinf_scale_shift_on(evinf_family(), ctl))
  ctl_f <- ctl; ctl_f$fix_scale <- TRUE
  expect_false(evinf:::evinf_scale_shift_on(gpd, ctl_f))
  ctl_l <- ctl; ctl_l$scale_shift <- FALSE
  expect_false(evinf:::evinf_scale_shift_on(gpd, ctl_l))
  expect_true(evinf:::evinf_scale_shift_on(gpd, ctl))
})

test_that("the ascent's log-likelihood trace never falls, full sample and bootstrap path (round15 0.2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- gpd_fit_cs(g2, formula_scale = ~ x1)
  s <- gpd_state(m)
  ctl <- evinf_control(c_search = "ascent")
  # The c_boot_search = "ascent" bootstrap path: em_fit() on a resample from
  # the full-sample estimates (full_sample = FALSE), and the full-sample
  # ascent from a start fitted at a different C_EV.
  starts <- list(s$par, modifyList(s$par, list(C = 74)))
  rows <- list(seq_along(s$y), withr::with_seed(3, sample(length(s$y), replace = TRUE)))
  for (r in rows) for (st in starts) {
    x <- lapply(s$x, function(v) if (is.matrix(v)) v[r, , drop = FALSE] else if (length(v) == length(s$y)) v[r] else v)
    ini <- evinf:::evinf_par_as_ini(st)
    out <- NULL
    utils::capture.output(out <- suppressWarnings(evinf:::em_fit(
      s$y[r], x, ini, ctl, model = "evzinb", full_sample = FALSE, family = gpd
    )))
    tr <- out$log.lik.vec.all
    tr <- tr[is.finite(tr)]
    expect_true(all(diff(tr) >= -1e-6 * abs(tr[-1])), label = "monotone trace")
    expect_gte(out$log.lik, evinf:::evinf_loglik_at(s$y[r], x, ini, gpd) - 1e-6)
  }
})

test_that("a warm start across C_EV keeps the better convention (round15 0.2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- gpd_fit_cs(g2, formula_scale = ~ x1)
  s <- gpd_state(m)
  ctl <- evinf_control()
  for (C in c(58, 74, 153, 190)) {
    st <- evinf:::evinf_start_at_c(s$par, C, s$y, s$x, gpd, ctl)
    expect_identical(st$C, C)
    rel <- s$par; rel$C <- C
    sh <- evinf:::evinf_shift_scale(s$par, s$par$C, C, s$x)
    ll <- function(p) evinf:::evinf_loglik_at(s$y, s$x, p, gpd)
    expect_identical(ll(st), max(ll(rel), if (evinf:::evinf_scale_feasible(
      evinf:::em_extend_design(s$x, length(s$y)), sh$Beta.Scale, ctl)) ll(sh) else -Inf))
  }
  # ev = "pareto": exactly ini$C <- C.
  mp <- suppressMessages(evzinb(y ~ x1 + x2 + x3, data = g2, bootstrap = FALSE))
  p <- mp$coef
  st <- evinf:::evinf_start_at_c(p, 74, mp$data$y, evinf:::evinf_object_xobj(mp),
                                 evinf_family(), ctl)
  p$C <- 74
  expect_identical(st, p)
})

test_that("the gpd screen adds the absolute convention's best candidates (round15 0.2)", {
  g2 <- evinf_fixture_data("genevzinb2")
  m <- gpd_fit_cs(g2, formula_scale = ~ x1)
  s <- gpd_state(m)
  cand <- evinf:::em_c_candidates(s$y, c(40, 400), FALSE)
  ctl <- evinf_control()
  n <- 3L
  scr <- evinf:::evinf_profile_screen(s$y, s$x, list(s$par), cand, gpd, n, control = ctl)
  rel <- evinf:::evinf_profile_screen(s$y, s$x, list(s$par), cand, gpd, n)
  ll_abs <- evinf:::evinf_profile_abs(s$y, s$x, s$par, cand, gpd, ctl)
  top_abs <- cand[utils::head(order(ll_abs, decreasing = TRUE), n)]
  expect_identical(scr, sort(unique(c(rel, top_abs))))
  # Under the internal flag, round 14's screen.
  ctl$scale_shift <- FALSE
  expect_identical(
    evinf:::evinf_profile_screen(s$y, s$x, list(s$par), cand, gpd, n, control = ctl), rel
  )
})

test_that("a gpd profile search never ends below the Pareto fit and selects its profile's argmax (round15 0.2)", {
  # genevzinb2 and sim_evzinb; hks in the skip_on_cran block below.
  data(sim_evzinb, package = "evinf", envir = environment())
  sets <- list(
    g2 = list(d = evinf_fixture_data("genevzinb2"), f = y ~ x1 + x2 + x3),
    sim = list(d = sim_evzinb, f = y ~ x1 + x2 + x3)
  )
  for (nm in names(sets)) {
    d <- sets[[nm]]$d
    f <- sets[[nm]]$f
    mp <- gpd_fit_cs(d, f, family = evinf_family())
    for (fs in list(NULL, ~ x1)) {
      m <- gpd_fit_cs(d, f, formula_scale = fs)
      expect_gte(m$log.lik, mp$log.lik - 1e-8)
      pr <- m$c_profile
      expect_identical(m$coef$C, pr$c[which.max(pr$loglik)])
      expect_equal(max(pr$loglik), m$log.lik, tolerance = 1e-10)
      # The Pareto anchor's profile is stored for plot(type = "c_profile").
      expect_s3_class(m$c_profile_pareto, "data.frame")
      expect_named(m$c_profile_pareto, c("c", "loglik"))
    }
    expect_null(mp$c_profile_pareto)
  }
})

test_that("on hks every gpd specification beats the Pareto fit at its own searched C_EV (round15 0.2)", {
  skip_on_cran()
  data(hks, package = "evinf", envir = environment())
  f <- osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp
  fp <- ~ log1p(troopLag)
  fit <- function(family, fs = NULL, control = evinf_control()) {
    suppressWarnings(suppressMessages(evzinb(
      f, formula_pareto = fp, formula_scale = fs, family = family, data = hks,
      bootstrap = FALSE, control = control
    )))
  }
  mp <- fit(evinf_family())
  for (fs in list(NULL, fp)) {
    m <- fit(gpd, fs)
    # Round 14: C_EV = 147, below the Pareto fit (LR -0.91 and -0.40).
    expect_gte(m$log.lik, mp$log.lik)
    expect_identical(m$coef$C, m$c_profile$c[which.max(m$c_profile$loglik)])
  }
})
