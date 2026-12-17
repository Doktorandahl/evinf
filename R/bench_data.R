# round10 J.3 (audit §5.11, decision D8): a benchmark data generator rather
# than a bundled data file, so inst/bench/bench_evinf.R (and anyone doing
# their own scale/stress testing) can ask for whatever n they need -- a
# 100-row and a 20000-row benchmark case, say -- without the installed
# package carrying an extra .rda per size.
#
# round13g A1: one generator for every simulated data set in the package.
# `scenario = "bench"` is the round-10 DGP, bit-identical for model =
# "evzinb"; `scenario = "example"` is the DGP of the example data sets
# sim_evzinb / sim_evinb (data-raw/sim_evzinb.R, data-raw/sim_evinb.R).

# The true parameters of each scenario. Coefficient vectors are named by
# covariate; a covariate a component does not use has coefficient 0.
evinf_sim_defaults <- function(scenario) {
  nm <- c("(Intercept)", "x1", "x2", "x3")
  switch(
    scenario,
    bench = list(
      beta_nb = stats::setNames(c(1.5, 0.4, -0.3, 0.2), nm),
      alpha_nb = 0.8,
      beta_zc = stats::setNames(c(-0.5, 0.8, -0.5, 0), nm),
      beta_ev = stats::setNames(c(-2.5, 0.5, 0, 0.3), nm),
      beta_pl = stats::setNames(c(0.6, 0.15, 0, 0), nm),
      C = 50
    ),
    example = list(
      beta_nb = stats::setNames(c(1, 0.5, -0.3, 0.2), nm),
      alpha_nb = 0.5,
      beta_zc = stats::setNames(c(-1, 0, 0.5, 0), nm),
      beta_ev = stats::setNames(c(-3.1, 0.6, 0, 0.4), nm),
      beta_pl = stats::setNames(c(0.9, -0.3, 0.2, 0), nm),
      C = 50,
      exposure_meanlog = 0,
      exposure_sdlog = 0.5
    )
  )
}

# A linear predictor b0 + b1 x1 + b2 x2 + b3 x3, summed left to right. For
# the bench scenario this reproduces the round-10 expressions bit for bit:
# a zero coefficient adds an exact zero, and a + (-b) == a - b in IEEE.
evinf_sim_eta <- function(beta, x1, x2, x3) {
  beta[["(Intercept)"]] + beta[["x1"]] * x1 + beta[["x2"]] * x2 +
    beta[["x3"]] * x3
}

#' Simulate data from an EVZINB or EVINB model with known true parameters
#'
#' The generator behind the package's simulated data sets. It draws \code{n}
#' observations from an EVZINB (\code{model = "evzinb"}) or EVINB
#' (\code{model = "evinb"}) mixture with fixed true parameters, chosen by
#' \code{scenario} and overridable through \code{params}.
#'
#' \itemize{
#'   \item \code{scenario = "bench"} is the benchmark DGP of
#'     \code{inst/bench/bench_evinf.R} and scale testing: covariates
#'     \code{x1}, \code{x2}, \code{x3}, all N(0, 1).
#'   \item \code{scenario = "example"} is the DGP of the example data sets
#'     \code{\link{sim_evzinb}} and \code{\link{sim_evinb}}: covariates
#'     \code{x1}, \code{x2} (N(0, 1)), \code{x3} (Bernoulli(0.5)), a
#'     three-level factor \code{g} with no effect, and an exposure for
#'     \code{offset(log(exposure))} in the count component.
#' }
#'
#' @param n Number of observations.
#' @param seed The seed, \code{1} by default, so the same call always returns
#'   the same data. The caller's \code{.Random.seed} is left untouched (the
#'   same convention as \code{simulate()}/\code{predict(type = "draws")}).
#'   \code{NULL} draws from the caller's RNG stream instead, which is not
#'   reproducible unless the caller sets a seed first.
#' @param model \code{"evzinb"} (zero, count and extreme-value states) or
#'   \code{"evinb"} (no zero state). An \code{"evinb"} data set uses the
#'   same covariates and count, extreme-value and Pareto parameters as the
#'   \code{"evzinb"} one of the same scenario.
#' @param scenario \code{"bench"} or \code{"example"}; see Details.
#' @param params \code{NULL}, or a named list overriding any of the
#'   scenario's defaults: \code{beta_nb}, \code{alpha_nb}, \code{beta_zc},
#'   \code{beta_ev}, \code{beta_pl}, \code{C}, and for \code{"example"}
#'   \code{exposure_meanlog}, \code{exposure_sdlog}. Coefficient vectors are
#'   named \code{"(Intercept)"}, \code{"x1"}, \code{"x2"}, \code{"x3"}; a
#'   partial vector overrides only the coefficients it names.
#' @param latent If \code{TRUE}, add a column \code{state} with each
#'   observation's true latent state (\code{"zero"}, \code{"count"} or
#'   \code{"evi"}).
#' @param ev The extreme-value state's distribution: \code{"pareto"} (the
#'   default; the data are exactly those of earlier versions) or
#'   \code{"gpd"}, a discretised generalized Pareto with the same threshold
#'   \eqn{C} and shape, and scale \eqn{\kappa = C \exp(x'\delta)} (see
#'   \code{\link{evinf_family}()}). The draws use the same random numbers as
#'   the Pareto ones, so at \eqn{\delta = 0} the two data sets are identical.
#' @param scale The scale coefficients \eqn{\delta} of \code{ev = "gpd"}:
#'   \code{NULL} for the default \eqn{\delta}, \code{(Intercept)} 0.5 and
#'   \code{x2} 0.4 (so \eqn{\kappa / C} has median about 1.65 and varies
#'   with a covariate the Pareto shape does not use), or a numeric vector
#'   named from \code{"(Intercept)"}, \code{"x1"}, \code{"x2"}, \code{"x3"},
#'   overriding the coefficients it names. Ignored for \code{ev = "pareto"}.
#'
#' @details The states are drawn from a multinomial logit with the count
#'   state as the baseline: the zero state (\code{evzinb} only) with
#'   log-odds \eqn{x'\beta_{ZC}}, the extreme-value state with log-odds
#'   \eqn{x'\beta_{EV}}. The count state is negative binomial with
#'   \eqn{\mu = \exp(x'\beta_{NB})} (times \code{exposure} under
#'   \code{"example"}) and dispersion \eqn{\alpha_{NB}}, the
#'   extreme-value state a discretised Pareto tail with threshold \eqn{C}
#'   and shape \eqn{\alpha_{PL} = \exp(x'\beta_{PL})}. Coefficients are on
#'   the same scale as \code{coef()} reports them.
#'
#'   True parameters of \code{scenario = "bench"}:
#'   \tabular{lrrrr}{
#'     Component \tab (Intercept) \tab x1 \tab x2 \tab x3 \cr
#'     Count, \eqn{\log\mu} \tab 1.5 \tab 0.4 \tab -0.3 \tab 0.2 \cr
#'     Zero state, log-odds \tab -0.5 \tab 0.8 \tab -0.5 \tab 0 \cr
#'     EV state, log-odds \tab -2.5 \tab 0.5 \tab 0 \tab 0.3 \cr
#'     Pareto, \eqn{\log\alpha_{PL}} \tab 0.6 \tab 0.15 \tab 0 \tab 0 \cr
#'   }
#'   with \eqn{\alpha_{NB} = 0.8} and \eqn{C = 50}. For those of
#'   \code{scenario = "example"} see \code{\link{sim_evzinb}}.
#'
#' @return A tibble with columns \code{y}, \code{x1}, \code{x2}, \code{x3};
#'   under \code{"example"} also \code{g} and \code{exposure}; with
#'   \code{latent = TRUE} also \code{state}.
#' @seealso \code{\link{sim_evzinb}}, \code{\link{sim_evinb}}
#' @export
#'
#' @examples
#' d <- evinf_bench_data(200)
#' # The call that reproduces the bundled sim_evzinb (bit-for-bit on the
#' # platform that wrote it; elsewhere rnorm() can differ in the last bit):
#' all.equal(evinf_bench_data(1000, seed = 1, scenario = "example"),
#'           sim_evzinb)
#' # A heavier tail:
#' d2 <- evinf_bench_data(500, scenario = "example",
#'                        params = list(beta_pl = c("(Intercept)" = 0)))
#' # A generalized Pareto tail (scale varying with x2):
#' d3 <- evinf_bench_data(500, seed = 2, ev = "gpd")
#' \donttest{
#' m <- evzinb(y ~ x1 + x2 + x3, data = d, bootstrap = FALSE)
#' }
evinf_bench_data <- function(n = 1000, seed = 1, model = c("evzinb", "evinb"),
                             scenario = c("bench", "example"), params = NULL,
                             latent = FALSE, ev = c("pareto", "gpd"),
                             scale = NULL) {
  model <- match.arg(model)
  scenario <- match.arg(scenario)
  ev <- match.arg(ev)
  p <- evinf_sim_params(scenario, params)
  # round14 D1: the GPD scale coefficients (checked even when ev = "pareto"
  # ignores them, so a misnamed vector never passes silently).
  delta <- evinf_sim_scale(scale)

  evinf_with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- stats::rnorm(n)
    if (scenario == "bench") {
      x3 <- stats::rnorm(n)
    } else {
      x3 <- stats::rbinom(n, 1L, 0.5)
      g <- factor(sample(c("a", "b", "c"), n, replace = TRUE),
                  levels = c("a", "b", "c"))
      exposure <- stats::rlnorm(n, p$exposure_meanlog, p$exposure_sdlog)
    }

    eta_evi <- evinf_sim_eta(p$beta_ev, x1, x2, x3)
    if (model == "evzinb") {
      eta_zero <- evinf_sim_eta(p$beta_zc, x1, x2, x3)
      sp <- evinf_stable_props3(eta_zero, eta_evi)
    } else {
      p_evi <- stats::plogis(eta_evi)
      sp <- cbind(zero = 0, count = 1 - p_evi, evi = p_evi)
    }

    mu <- if (scenario == "bench") {
      exp(evinf_sim_eta(p$beta_nb, x1, x2, x3))
    } else {
      exp(evinf_sim_eta(p$beta_nb, x1, x2, x3) + log(exposure))
    }
    alpha_nb <- p$alpha_nb
    C <- p$C
    alpha_pl <- exp(evinf_sim_eta(p$beta_pl, x1, x2, x3))

    state_draw <- stats::runif(n)
    count_draws <- stats::rnbinom(n, mu = mu, size = 1 / alpha_nb)
    pl_draws <- if (ev == "gpd") {
      rgpd_disc(n, C, C * exp(evinf_sim_eta(delta, x1, x2, x3)), alpha_pl)
    } else {
      rpareto_disc(n, C, alpha_pl)
    }

    state <- dplyr::case_when(
      state_draw <= sp[, "zero"] ~ "zero",
      state_draw <= sp[, "zero"] + sp[, "count"] ~ "count",
      TRUE ~ "evi"
    )
    y <- dplyr::case_when(
      state == "zero" ~ 0,
      state == "count" ~ count_draws,
      TRUE ~ pl_draws
    )

    out <- tibble::tibble(y = as.numeric(y), x1 = x1, x2 = x2, x3 = x3)
    if (scenario == "example") {
      out$g <- g
      out$exposure <- exposure
    }
    if (isTRUE(latent)) {
      out$state <- state
    }
    out
  })
}

# The scenario's true parameters with `params` laid over them; a partial
# coefficient vector replaces only the coefficients it names.
evinf_sim_params <- function(scenario, params) {
  p <- evinf_sim_defaults(scenario)
  if (is.null(params)) {
    return(p)
  }
  if (!is.list(params) || is.null(names(params)) || any(names(params) == "")) {
    stop("evinf_bench_data(): `params` must be a named list.", call. = FALSE)
  }
  bad <- setdiff(names(params), names(p))
  if (length(bad)) {
    stop("evinf_bench_data(): unknown `params` for scenario \"", scenario,
         "\": ", paste(bad, collapse = ", "), ". Known: ",
         paste(names(p), collapse = ", "), ".", call. = FALSE)
  }
  for (nm in names(params)) {
    v <- params[[nm]]
    if (grepl("^beta_", nm)) {
      if (!is.numeric(v) || is.null(names(v)) ||
          !all(names(v) %in% names(p[[nm]]))) {
        stop("evinf_bench_data(): `params$", nm, "` must be a numeric vector ",
             "named from ", paste(names(p[[nm]]), collapse = ", "), ".",
             call. = FALSE)
      }
      p[[nm]][names(v)] <- v
    } else {
      if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) {
        stop("evinf_bench_data(): `params$", nm, "` must be a single number.",
             call. = FALSE)
      }
      p[[nm]] <- v
    }
  }
  p
}

# round14 D1: evinf_bench_data()'s GPD scale coefficients, the default
# delta = ((Intercept) 0.5, x2 0.4) with `scale` laid over it.
evinf_sim_scale <- function(scale) {
  delta <- stats::setNames(c(0.5, 0, 0.4, 0), c("(Intercept)", "x1", "x2", "x3"))
  if (is.null(scale)) {
    return(delta)
  }
  if (!is.numeric(scale) || is.null(names(scale)) ||
      !all(names(scale) %in% names(delta)) || anyNA(scale)) {
    stop("evinf_bench_data(): `scale` must be a numeric vector named from ",
         paste(names(delta), collapse = ", "), ".", call. = FALSE)
  }
  delta[names(scale)] <- scale
  delta
}
