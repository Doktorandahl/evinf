# Discretised generalized Pareto distribution for the extreme-value component
# of an evinf_family(ev = "gpd") fit (round14 B1).
#
# For an integer outcome y, threshold u > 0 (C_EV), scale kappa > 0 and shape
# alpha > 0 this is the floor() of the continuous generalized Pareto (Lomax)
# with location u, scale kappa and tail index alpha, so that
# P(Y >= y) = S(y) = (kappa / a)^alpha exactly, with a = y - u + kappa
# (computed as y + (kappa - u), so that a = y exactly at kappa = u), and
#
#   pmf  f(y) = S(y) - S(y + 1)                       for y >= u, else 0
#            = (kappa / a)^alpha - (kappa / (a + 1))^alpha
#   cdf  F(y) = 1 - S(y + 1) = 1 - (kappa / (a + 1))^alpha   for y >= u, else 0
#   qf   Q(p) = smallest integer y with F(y) >= p
#            = ceiling((u - kappa) + kappa / (1 - p)^(1/alpha) - 1)
#   rng  floor((u - kappa) + kappa * U^(-1/alpha)),  U ~ Uniform(0, 1)
#
# At kappa = u (a = y) every one of these is the discretised Pareto of
# R/dist_pareto.R with C = u, and each is written so that it then reduces to
# the same floating-point operations (u - kappa = 0 is added exactly), so
# they agree exactly there.
#
# dgpd_disc(log = TRUE) evaluates the log-pmf in the log-space form the C++
# likelihood uses,
#
#   log f(y) = alpha * (log kappa - log a) + log1mexp(alpha * log1p(1 / a))
#            = -alpha * log1p((y - u) / kappa) + log1mexp(alpha * log1p(1 / a)),
#
# with log1mexp(x) = log(1 - exp(-x)) evaluated stably (Maechler 2012), which
# stays finite and accurate where the pmf itself underflows (large y, large
# alpha). It is the same expression the C++ likelihood uses for ev = "gpd".
# Every argument is vectorised and recycled.

# log(1 - exp(-x)) for x > 0, accurate for small and large x (Maechler 2012,
# "Accurately computing log(1 - exp(-|a|))", the Rmpfr vignette).
evinf_log1mexp <- function(x) {
  ifelse(x > log(2), log1p(-exp(-x)), log(-expm1(-x)))
}

#' @keywords internal
pgpd_disc <- function(q, u, kappa, alpha) {
  out <- 1 - (kappa / ((q + 1) + (kappa - u)))^alpha
  out[q < u] <- 0
  out[!is.finite(out)] <- 0
  out[out < 0] <- 0
  out
}

#' @keywords internal
dgpd_disc <- function(x, u, kappa, alpha, log = FALSE) {
  if (!isTRUE(log)) {
    return(pgpd_disc(x, u, kappa, alpha) - pgpd_disc(x - 1, u, kappa, alpha))
  }
  n <- max(length(x), length(u), length(kappa), length(alpha))
  x <- rep_len(x, n); u <- rep_len(u, n)
  kappa <- rep_len(kappa, n); alpha <- rep_len(alpha, n)
  # round15 E1: evaluated on the support only (below u, log1p() of less
  # than -1 would warn "NaNs produced" before being overwritten).
  out <- rep(-Inf, n)
  s <- !(x < u)
  s[is.na(s)] <- TRUE
  a <- x[s] + (kappa[s] - u[s])
  out[s] <- -alpha[s] * log1p((x[s] - u[s]) / kappa[s]) +
    evinf_log1mexp(alpha[s] * log1p(1 / a))
  out
}

#' @keywords internal
qgpd_disc <- function(p, u, kappa, alpha) {
  # F(y) >= p  <=>  (kappa / (y + 1 - u + kappa))^alpha <= 1 - p
  #           <=>  y >= (u - kappa) + kappa / (1 - p)^(1/alpha) - 1
  n <- max(length(p), length(u), length(kappa), length(alpha))
  p <- rep_len(p, n)
  m <- rep_len(ceiling(u), n)           # support minimum
  y <- ceiling((u - kappa) + kappa / (1 - p)^(1 / alpha) - 1)
  y <- pmax(y, m)
  y[p <= 0] <- m[p <= 0]
  y[p >= 1] <- Inf
  y
}

#' @keywords internal
rgpd_disc <- function(n, u, kappa, alpha) {
  floor((u - kappa) + kappa * stats::runif(n)^(-1 / alpha))
}

# --- tail summaries (round15 E3) -------------------------------------------
#
# The point predictions use summaries of the continuous EV-state law. For
# the Pareto (kappa = u) they are closed form: E[1/Y] = alpha / (u (alpha +
# 1)) and exp(E[log Y]) = u exp(1 / alpha). Under the GPD write Y = u +
# kappa (e^T - 1), T ~ Exp(alpha), and Y0 = u e^T for the Pareto with the
# same threshold and tail index; then
#
#   E[1/Y]   = alpha / (u (alpha + 1)) + E[1/Y - 1/Y0],
#   E[log Y] = log u + 1 / alpha       + E[log(Y / Y0)],
#
# where the corrections are bounded integrands,
#
#   1/Y - 1/Y0  = (1 - r)(1 - e^-t) / (u - kappa + kappa e^t),
#   log(Y / Y0) = log(r + (1 - r) e^-t),          r = kappa / u,
#
# that vanish identically at kappa = u (so the Pareto values come back
# exactly there). They are integrated against alpha e^(-alpha t) by
# Gauss-Legendre on panels [0, eps] and a geometric grid from eps to
# 45 / alpha (where the exponential weight is e^-45), eps = 1e-4 min(1, 1/r)
# resolving the corrections' scale log(1 + u / kappa) near 0. Against
# integrate() at rel.tol 1e-12 the relative error is below 1e-12 for
# kappa / u in [0.1, 1000] and alpha in [0.01, 500].

evinf_gl_nodes <- local({
  cache <- list()
  function(m) {
    key <- as.character(m)
    if (is.null(cache[[key]])) {
      # Golub-Welsch: the nodes are the eigenvalues of the Jacobi matrix.
      j <- seq_len(m - 1)
      b <- j / sqrt(4 * j^2 - 1)
      J <- matrix(0, m, m)
      J[cbind(j, j + 1)] <- b
      J[cbind(j + 1, j)] <- b
      e <- eigen(J, symmetric = TRUE)
      o <- order(e$values)
      cache[[key]] <<- list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
    }
    cache[[key]]
  }
})

# E[1/Y - 1/Y0] (what = "inv") or E[log(Y / Y0)] (what = "log"), vectorised
# and recycled over u, kappa, alpha.
evinf_gpd_tail_correction <- function(u, kappa, alpha, what = c("inv", "log"),
                                      m = 12L, panels = 24L) {
  what <- match.arg(what)
  n <- max(length(u), length(kappa), length(alpha))
  u <- rep_len(u, n)
  kappa <- rep_len(kappa, n)
  alpha <- rep_len(alpha, n)
  gl <- evinf_gl_nodes(m)
  r <- kappa / u
  eps <- 1e-4 * pmin(1, 1 / r)
  tmax <- pmax(45 / alpha, 10 * eps)
  k <- (seq_len(panels) - 1) / (panels - 1)
  edges <- cbind(0, eps * (tmax / eps)^matrix(k, n, panels, byrow = TRUE))
  out <- numeric(n)
  for (p in seq_len(panels)) {
    h <- (edges[, p + 1] - edges[, p]) / 2
    c0 <- (edges[, p + 1] + edges[, p]) / 2
    for (q in seq_len(m)) {
      t <- c0 + h * gl$x[q]
      f <- if (what == "log") {
        log(r + (1 - r) * exp(-t))
      } else {
        (1 - r) * (-expm1(-t)) / (u - kappa + kappa * exp(t))
      }
      out <- out + h * gl$w[q] * f * alpha * exp(-alpha * t)
    }
  }
  out
}

# 1 / E[1/Y] and exp(E[log Y]) of the continuous GPD EV state.
evinf_gpd_harmonic <- function(u, kappa, alpha) {
  1 / (alpha / (u * (alpha + 1)) + evinf_gpd_tail_correction(u, kappa, alpha, "inv"))
}
evinf_gpd_explog <- function(u, kappa, alpha) {
  u * exp(1 / alpha + evinf_gpd_tail_correction(u, kappa, alpha, "log"))
}
