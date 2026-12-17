# round14 B: the discretised generalized Pareto EV state -- the R reference
# functions (R/dist_gpd.R), the C++ log-pmf and its exact derivatives, and the
# C++ log-likelihood against an R reference built from dgpd_disc().

# --- C++ kernel: log-pmf and exact derivatives (round14 B2) -----------------

# The C++ kernel at (alpha, kappa, y - u); a = (y - u) + kappa.
gpd_cpp <- function(alpha, kappa, ymu) evinf:::gpd_derivs_vec(alpha, kappa, ymu)

# (s, t) = (log alpha, log kappa) at fixed y - u, so a = (y - u) + kappa.
gpd_lpmf_st <- function(s, t, ymu) {
  gpd_cpp(exp(s), exp(t), ymu)[, "logpmf"]
}

# Richardson-extrapolated central first difference, O(h^4).
fd1_rich <- function(f, x, h) {
  d <- function(h) (f(x + h) - f(x - h)) / (2 * h)
  (4 * d(h / 2) - d(h)) / 3
}

# --- B4: range and accuracy against Rmpfr -----------------------------------

# --- B3: the C++ log-likelihood against an R reference ----------------------

gpd_loglik_ref <- function(m, beta_sc, x_sc, off_sc = 0) {
  ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m))
  cf <- m$coef
  y <- m$data$y
  u <- cf$C
  eta_z <- drop(ext$zc %*% cf$Beta.multinom.ZC)
  eta_e <- drop(ext$pl_mult %*% cf$Beta.multinom.PL)
  den <- 1 + exp(eta_z) + exp(eta_e)
  p0 <- exp(eta_z) / den; p1 <- 1 / den; p2 <- exp(eta_e) / den
  mu <- exp(drop(ext$nb %*% cf$Beta.NB) + ext$offset)
  fnb <- stats::dnbinom(y, size = 1 / cf$Alpha.NB, mu = mu)
  alpha <- exp(drop(ext$pl %*% cf$Beta.PL))
  kappa <- u * exp(drop(cbind(1, x_sc) %*% beta_sc) + off_sc)
  fev <- ifelse(y >= u, evinf:::dgpd_disc(y, u, kappa, alpha), 0)
  sum(log(p0 * (y == 0) + p1 * fnb + p2 * fev))
}

test_that("dgpd_disc / pgpd_disc at kappa = u are the discretised Pareto exactly (round14 B1)", {
  for (u in c(1, 5, 37, 50)) for (alpha in c(0.05, 0.7, 1, 3.2)) {
    y <- c(0:(3 * u), 10^(2:6))
    expect_identical(evinf:::dgpd_disc(y, u, u, alpha), evinf:::dpareto_disc(y, u, alpha))
    expect_identical(evinf:::pgpd_disc(y, u, u, alpha), evinf:::ppareto_disc(y, u, alpha))
    p <- c(0, 1e-9, 0.1, 0.5, 0.9, 0.999, 1)
    expect_identical(evinf:::qgpd_disc(p, u, u, alpha), evinf:::qpareto_disc(p, u, alpha))
  }
})


test_that("dgpd_disc sums to one, and pgpd_disc is its cumulative sum (round14 B1)", {
  for (u in c(1, 12, 50)) for (k in c(0.1, 1, 7.5) * u) for (alpha in c(0.3, 1, 4)) {
    Y <- u + 5000
    y <- u:Y
    d <- evinf:::dgpd_disc(y, u, k, alpha)
    S_tail <- (k / ((Y + 1) - u + k))^alpha     # P(Y > Y)
    expect_equal(sum(d) + S_tail, 1, tolerance = 1e-12)
    expect_equal(evinf:::pgpd_disc(y, u, k, alpha), cumsum(d), tolerance = 1e-12)
    expect_identical(evinf:::dgpd_disc(u - (1:3), u, k, alpha), c(0, 0, 0))
    expect_identical(evinf:::pgpd_disc(u - (1:3), u, k, alpha), c(0, 0, 0))
    # The log-pmf is the log of the pmf, formed here as a difference of
    # survivor values (a difference of cdf values loses ~log10(1 / f) digits).
    a <- y[1:200] + (k - u)
    expect_equal(evinf:::dgpd_disc(y[1:200], u, k, alpha, log = TRUE),
                 log((k / a)^alpha - (k / (a + 1))^alpha), tolerance = 1e-10)
  }
})


test_that("qgpd_disc inverts pgpd_disc (round14 B1)", {
  p <- c(0, 1e-12, 1e-4, 0.01, 0.25, 0.5, 0.75, 0.99, 0.9999, 1)
  for (u in c(1, 50)) for (k in c(0.1, 1, 20) * u) for (alpha in c(0.2, 1, 5)) {
    q <- evinf:::qgpd_disc(p, u, k, alpha)
    expect_identical(q[1], ceiling(u))
    expect_identical(q[length(p)], Inf)
    inner <- 2:(length(p) - 1)
    # Smallest q with F(q) >= p (up to floating-point rounding of F at q - 1).
    expect_true(all(evinf:::pgpd_disc(q[inner], u, k, alpha) >= p[inner] - 1e-12))
    below <- q[inner] - 1
    ok <- below >= u
    expect_true(all(evinf:::pgpd_disc(below[ok], u, k, alpha) < p[inner][ok] + 1e-12))
  }
  # Recycled over every argument.
  expect_identical(evinf:::qgpd_disc(0, c(5, 7), c(1, 2), 1), c(5, 7))
  # rgpd_disc at kappa = u draws exactly what rpareto_disc does.
  set.seed(3); x1 <- evinf:::rgpd_disc(50, 50, 50, 1.3)
  set.seed(3); x2 <- evinf:::rpareto_disc(50, 50, 1.3)
  expect_identical(x1, x2)
})


test_that("rgpd_disc draws follow dgpd_disc (chi-square, 1e5 draws; round14 B1)", {
  skip_on_cran()
  set.seed(20261217)
  for (par in list(c(u = 50, k = 15, alpha = 1.1), c(u = 5, k = 40, alpha = 2.5))) {
    x <- evinf:::rgpd_disc(1e5, par[["u"]], par[["k"]], par[["alpha"]])
    expect_true(all(x >= par[["u"]]))
    # Bins: every support point with expected count >= 20, then the tail.
    p <- evinf:::dgpd_disc(par[["u"]]:(par[["u"]] + 1e5), par[["u"]], par[["k"]], par[["alpha"]])
    keep <- which(cumsum(p * 1e5 >= 20) == seq_along(p))
    last <- par[["u"]] + max(keep) - 1
    probs <- c(p[keep], 1 - evinf:::pgpd_disc(last, par[["u"]], par[["k"]], par[["alpha"]]))
    obs <- c(tabulate(x - par[["u"]] + 1, nbins = length(keep)), sum(x > last))
    test <- suppressWarnings(stats::chisq.test(obs, p = probs, rescale.p = TRUE))
    expect_gt(test$p.value, 0.001)
  }
})


test_that("the C++ GPD log-pmf matches dgpd_disc(log = TRUE) (round14 B1)", {
  grid <- expand.grid(alpha = c(1e-3, 0.05, 0.7, 3, 50), u = c(5, 50),
                      kr = c(0.1, 1, 30), dy = c(0, 1, 7, 100, 1e4))
  cpp <- gpd_cpp(grid$alpha, grid$kr * grid$u, grid$dy)[, "logpmf"]
  ref <- evinf:::dgpd_disc(grid$u + grid$dy, grid$u, grid$kr * grid$u, grid$alpha, log = TRUE)
  expect_equal(cpp, ref, tolerance = 1e-13)
})


test_that("the GPD gradient and Hessian in (log alpha, log kappa) match Richardson differences (round14 B2)", {
  grid <- expand.grid(alpha = c(0.02, 0.3, 1, 4, 20), u = c(5, 50),
                      kr = c(0.1, 0.5, 1, 8),           # 0.1 = the default floor
                      dy = c(0, 1, 6, 49, 3000))         # dy = 0 is y = u
  for (r in seq_len(nrow(grid))) {
    g <- grid[r, ]
    s <- log(g$alpha); t <- log(g$kr * g$u)
    an <- gpd_cpp(g$alpha, g$kr * g$u, g$dy)
    h <- 1e-3
    # Gradient from the log-pmf; Hessian from the analytic gradient.
    num_gs <- fd1_rich(function(x) gpd_lpmf_st(x, t, g$dy), s, h)
    num_gt <- fd1_rich(function(x) gpd_lpmf_st(s, x, g$dy), t, h)
    gs_at <- function(s, t) gpd_cpp(exp(s), exp(t), g$dy)[, "g_s"]
    gt_at <- function(s, t) gpd_cpp(exp(s), exp(t), g$dy)[, "g_t"]
    num_hss <- fd1_rich(function(x) gs_at(x, t), s, h)
    num_hst <- fd1_rich(function(x) gs_at(s, x), t, h)
    num_hts <- fd1_rich(function(x) gt_at(x, t), s, h)
    num_htt <- fd1_rich(function(x) gt_at(s, x), t, h)
    scale <- max(1, abs(an[, c("g_s", "g_t", "h_ss", "h_st", "h_tt")]))
    info <- paste(names(g), unlist(g), collapse = " ")
    expect_lt(abs(an[, "g_s"] - num_gs) / scale, 1e-6, label = paste("g_s", info))
    expect_lt(abs(an[, "g_t"] - num_gt) / scale, 1e-6, label = paste("g_t", info))
    expect_lt(abs(an[, "h_ss"] - num_hss) / scale, 1e-6, label = paste("h_ss", info))
    expect_lt(abs(an[, "h_st"] - num_hst) / scale, 1e-6, label = paste("h_st", info))
    expect_lt(abs(an[, "h_st"] - num_hts) / scale, 1e-6, label = paste("h_ts", info))
    expect_lt(abs(an[, "h_tt"] - num_htt) / scale, 1e-6, label = paste("h_tt", info))
  }
})


test_that("at kappa = u the GPD shape derivatives are the exact-Pareto ones (round14 B2)", {
  # g_s = alpha * dl/dalpha and h_ss = alpha dl/dalpha + alpha^2 d2l/dalpha2
  # of the Pareto log-pmf at (C = u, y): what the ev = "pareto" exact M-step
  # uses (times x and x x'). The tolerances allow for the Pareto code's
  # log(y / (y + 1)) form, which loses ~log10(y) digits.
  for (u in c(5, 50)) for (alpha in c(0.1, 1, 3)) for (y in u + c(0, 3, 400)) {
    an <- gpd_cpp(alpha, u, y - u)
    pl <- evinf:::delldbeta_pl_i_fun_exact(log(alpha), u, 1, y)
    expect_equal(unname(an[, "g_s"]), pl[1], tolerance = 1e-10)
    pl_h <- evinf:::d2elldbeta2_pl_i_fun_exact(log(alpha), u, 1, y)
    expect_equal(unname(an[, "h_ss"]), pl_h[1, 1], tolerance = 1e-8)
  }
})


test_that("the GPD log-pmf and derivatives are finite and accurate over the whole range (round14 B4, round15 0.3)", {
  skip_if_not_installed("Rmpfr")
  skip_on_cran()
  prec <- 300
  ref_one <- function(alpha, kappa, a) {
    m <- function(x) Rmpfr::mpfr(x, prec)
    al <- m(alpha); k <- m(kappa); A <- m(a); B <- A + 1
    l1 <- al * (log(k) - log(A)); l2 <- al * (log(k) - log(B))
    f <- exp(l1) - exp(l2)
    D <- log(B / A)
    r <- exp(-al * D); rho <- r / (1 - r)
    q1 <- k / A; q2 <- k / B; dq <- k / (A * B)
    gs <- al * ((log(k) - log(A)) + rho * D)
    gt <- al * ((1 - q1) - rho * dq)
    w12 <- -rho * (1 + rho)
    hss <- gs + w12 * (al * D)^2
    hst <- gt + w12 * (al * D) * (-al * dq)
    htt <- -al * (q1 * (1 - q1) + rho * dq * (1 - q1 - q2)) + w12 * (al * dq)^2
    as.numeric(c(logpmf = log(f), g_s = gs, g_t = gt, h_ss = hss, h_st = hst, h_tt = htt))
  }
  grid <- expand.grid(alpha = c(1e-3, 0.01, 0.05, 0.3, 1, 7, 50), u = c(1, 50, 1000),
                      kr = c(0.1, 0.5, 1, 25, 1000), dy = c(0, 1, 9, 1e3, 1e5, 1e7))
  # round15 0.3: and the corner the kappa ceiling (default 1e3) creates, where
  # a light tail stops: kappa / u at or near the ceiling with alpha as large
  # as alpha / kappa fixed then makes it (up to 3e4; genevzinb2's fits at the
  # ceiling reach a few hundred).
  corner <- expand.grid(alpha = c(200, 1e3, 1e4, 3e4), u = c(1, 50, 1000),
                        kr = c(500, 1000), dy = c(0, 1, 9, 1e3, 1e5, 1e7))
  grid <- rbind(grid, corner)
  # kappa / u in [kappa_floor, 1e3] and y up to 1e7.
  grid <- grid[grid$u + grid$dy <= 1e7, ]
  worst <- c(logpmf = 0, g_s = 0, g_t = 0, h_ss = 0, h_st = 0, h_tt = 0)
  for (r in seq_len(nrow(grid))) {
    g <- grid[r, ]
    k <- g$kr * g$u
    an <- gpd_cpp(g$alpha, k, g$dy)[1, names(worst)]
    ref <- ref_one(g$alpha, k, g$dy + k)
    expect_true(all(is.finite(an)), label = paste(unlist(g), collapse = " "))
    err <- abs(an - ref) / pmax(abs(ref), 1e-300)
    # Relative 1e-10, or absolute 1e-12 where the value is below that.
    ok <- err <= 1e-10 | abs(an - ref) <= 1e-12
    expect_true(all(ok), label = paste(c(unlist(g), signif(err, 3)), collapse = " "))
    worst <- pmax(worst, ifelse(abs(ref) > 1e-12, err, 0))
  }
})


test_that("the C++ ev = 'gpd' log-likelihood matches an R reference from dgpd_disc() (round14 B3)", {
  data(sim_evzinb, package = "evinf", envir = environment())
  fits <- list(
    genevzinb2 = list(m = fit_evzinb_fast(bootstrap = FALSE),
                      d = evinf_fixture_data("genevzinb2")),
    sim_evzinb = list(
      m = suppressMessages(evzinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
                                  data = sim_evzinb, bootstrap = FALSE,
                                  control = .fast_control())),
      d = sim_evzinb)
  )
  for (nm in names(fits)) {
    m <- fits[[nm]]$m
    d <- fits[[nm]]$d
    ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m))
    cf <- m$coef
    x_sc <- cbind(d$x1)
    n <- nrow(x_sc)
    call_cpp <- function(fun, ...) {
      fun(cf$Beta.multinom.ZC, cf$Beta.multinom.PL, cf$Beta.NB, cf$Alpha.NB,
          cf$Beta.PL, cf$C, ext$zc, ext$pl_mult, ext$nb, ext$pl, m$data$y,
          ext$offset, ext$offset_zc, ext$offset_pl_mult, ext$weights,
          0L, 0L, FALSE, ...)
    }
    for (beta_sc in list(c(0, 0), c(0.4, -0.3), c(-1.2, 0.5))) {
      for (off in list(rep(0, n), seq(-0.3, 0.3, length.out = n))) {
        cpp <- call_cpp(evinf:::log_lik_fun, 1L, cbind(1, x_sc), beta_sc, off)
        expect_equal(cpp, gpd_loglik_ref(m, beta_sc, x_sc, off), tolerance = 1e-10,
                     label = nm)
        prof <- call_cpp(evinf:::log_lik_profile_fun, 1L, cbind(1, x_sc), beta_sc, off)
        expect_identical(as.numeric(prof), cpp)
      }
    }
    # Several candidates at once, each as a single log_lik_fun() call.
    cands <- sort(unique(m$data$y[m$data$y >= cf$C]))[1:3]
    prof <- evinf:::log_lik_profile_fun(
      cf$Beta.multinom.ZC, cf$Beta.multinom.PL, cf$Beta.NB, cf$Alpha.NB,
      cf$Beta.PL, cands, ext$zc, ext$pl_mult, ext$nb, ext$pl, m$data$y,
      ext$offset, ext$offset_zc, ext$offset_pl_mult, ext$weights,
      0L, 0L, FALSE, 1L, cbind(1, x_sc), c(0.4, -0.3), NULL
    )
    one <- vapply(cands, function(cc) evinf:::log_lik_fun(
      cf$Beta.multinom.ZC, cf$Beta.multinom.PL, cf$Beta.NB, cf$Alpha.NB,
      cf$Beta.PL, cc, ext$zc, ext$pl_mult, ext$nb, ext$pl, m$data$y,
      ext$offset, ext$offset_zc, ext$offset_pl_mult, ext$weights,
      0L, 0L, FALSE, 1L, cbind(1, x_sc), c(0.4, -0.3), NULL), numeric(1))
    expect_identical(as.numeric(prof), one)
    # At Beta.Scale = 0 the gpd likelihood is the Pareto one, to rounding.
    pareto <- call_cpp(evinf:::log_lik_fun)
    expect_equal(pareto, m$log.lik)
    expect_equal(call_cpp(evinf:::log_lik_fun, 1L, cbind(1, x_sc), c(0, 0), NULL),
                 pareto, tolerance = 1e-12)
  }
  # ev = "gpd" without its scale block is an error, not a Pareto fit.
  m <- fits$genevzinb2$m
  ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m))
  cf <- m$coef
  expect_error(evinf:::log_lik_fun(
    cf$Beta.multinom.ZC, cf$Beta.multinom.PL, cf$Beta.NB, cf$Alpha.NB,
    cf$Beta.PL, cf$C, ext$zc, ext$pl_mult, ext$nb, ext$pl, m$data$y,
    ext$offset, ext$offset_zc, ext$offset_pl_mult, ext$weights,
    0L, 0L, FALSE, 1L), "needs x_sc_ext")
})
