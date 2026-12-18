# Standard S3 generics for evzinb / evinb objects (audit 4.1).
#
# coef(), vcov(), confint(), logLik(), AIC()/BIC() (via the logLik method),
# nobs(), formula(), terms(), model.frame(), fitted(), residuals(), simulate(),
# update(). These plug the models into modelsummary / marginaleffects / texreg /
# sandwich, which dispatch on exactly these.

#' @importFrom stats coef vcov confint nobs fitted residuals simulate update
NULL

# --- shared helpers ---------------------------------------------------------

# Component -> $coef slot name.
.evinf_coef_slots <- c(count = "Beta.NB", zero = "Beta.multinom.ZC",
                       evi = "Beta.multinom.PL", pareto = "Beta.PL",
                       scale = "Beta.Scale")

# Flatten one $coef list into a named vector: <component>_<term>, then alpha_nb
# (round9 E.1: omitted entirely, not NA, when the fit has no Alpha.NB -- a
# Poisson count state), then c_ev. `coefs` is object$coef (full model) or a
# bootstrap's $coef.
evinf_flatten_coef <- function(coefs, components) {
  pieces <- lapply(components, function(cn) {
    v <- coefs[[.evinf_coef_slots[[cn]]]]
    if (is.null(v)) {
      return(NULL)
    }
    stats::setNames(as.numeric(v), paste0(cn, "_", names(v)))
  })
  flat <- unlist(pieces, use.names = TRUE)
  alpha_piece <- if (is.null(coefs$Alpha.NB)) {
    NULL
  } else {
    stats::setNames(as.numeric(coefs$Alpha.NB), "alpha_nb")
  }
  c(flat, alpha_piece, c_ev = as.numeric(coefs$C))
}

# The canonical component list for an object (count/zero/evi/pareto, no zero for
# evinb; round14 A3: then scale for an ev = "gpd" fit).
evinf_components <- function(object) {
  base <- if (inherits(object, "evzinb")) {
    c("count", "zero", "evi", "pareto")
  } else {
    c("count", "evi", "pareto")
  }
  evinf_component_choices(object, base)
}

# n x p matrix of bootstrap coefficient draws, columns in coef() order/names.
evinf_boot_coef_matrix <- function(object, exclude_degenerate = TRUE) {
  if (is.null(object$bootstraps)) {
    stop("This requires a model fitted with bootstrap = TRUE.", call. = FALSE)
  }
  boots <- evinf_usable_bootstraps(object, exclude_degenerate)
  if (!length(boots)) {
    stop("No usable bootstrap fits (all errored or were degenerate); cannot ",
         "compute a bootstrap covariance. See failed_bootstraps().",
         call. = FALSE)
  }
  comps <- evinf_components(object)
  m <- do.call(rbind, lapply(boots, function(b) evinf_flatten_coef(b$coef, comps)))
  colnames(m) <- names(evinf_flatten_coef(object$coef, comps))
  m
}

# round9 D.2 (audit §5.6): sum(weights) -- the row count when weights = 1
# (the default, including every fit from before D.2).
evinf_nobs <- function(object) {
  w <- object$weights
  if (is.null(w)) nrow(object$data$x.nb) else sum(w)
}


# --- coef / vcov / confint -------------------------------------------------

#' Coefficients of an evzinb / evinb model
#'
#' @param object A fitted \code{evzinb} / \code{evinb} model.
#' @param component One of \code{"all"} (the default), \code{"count"},
#'   \code{"zero"}, \code{"evi"}, \code{"pareto"}, and for an
#'   \code{evinf_family(ev = "gpd")} fit \code{"scale"} (the coefficients of
#'   \eqn{\log(\kappa / C_{EV})}, named \code{scale_<term>}). Deprecated
#'   aliases \code{"nb"}, \code{"zi"}, \code{"evinf"} are accepted, with a
#'   warning; they will be removed in a future release.
#' @param ... Unused.
#' @return For \code{"all"}, a named numeric vector \code{<component>_<term>},
#'   \code{alpha_nb}, \code{c_ev}; for a single component the plain named vector.
#' @export
coef.evzinb <- function(object, component = "all", ...) {
  component <- normalize_component(component,
    evinf_component_choices(object, c("all", "count", "zero", "evi", "pareto")))
  if (component == "all") {
    return(evinf_flatten_coef(object$coef, evinf_components(object)))
  }
  v <- object$coef[[.evinf_coef_slots[[component]]]]
  if (is.null(v)) {
    stop("Component ", sQuote(component), " is not present in this model.",
         call. = FALSE)
  }
  stats::setNames(as.numeric(v), names(v))
}

#' @rdname coef.evzinb
#' @export
coef.evinb <- function(object, component = "all", ...) {
  component <- normalize_component(component,
    evinf_component_choices(object, c("all", "count", "evi", "pareto")))
  coef.evzinb(object, component = component, ...)
}

#' Bootstrap covariance matrix of an evzinb / evinb model
#'
#' @param object A fitted model with bootstraps.
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate
#'   (default \code{TRUE}); see \code{\link{evinf_control}}.
#' @param ... Unused.
#' @return The covariance matrix of the bootstrap coefficient draws, with the
#'   same names and order as \code{coef(object)} (includes \code{alpha_nb} and
#'   \code{c_ev}).
#' @details \code{c_ev} is estimated on the grid of unique observed values of
#'   the response, not by a smooth optimiser, so it sits on a discrete scale.
#'   Its bootstrap variance (and a percentile \code{confint()} on it) is
#'   meaningful, but delta-method standard errors that perturb \code{c_ev}
#'   continuously -- as \code{marginaleffects::avg_slopes()} etc. do -- should
#'   be read with that in mind. For uncertainty on covariate \emph{effects},
#'   prefer the bootstrap route, \code{\link{marginal_effects}()}.
#' @export
vcov.evzinb <- function(object, exclude_degenerate = TRUE, ...) {
  stats::cov(evinf_boot_coef_matrix(object, exclude_degenerate))
}

#' @rdname vcov.evzinb
#' @export
vcov.evinb <- function(object, exclude_degenerate = TRUE, ...) {
  stats::cov(evinf_boot_coef_matrix(object, exclude_degenerate))
}

#' Confidence intervals for an evzinb / evinb model
#'
#' @param object A fitted model with bootstraps.
#' @param parm Which parameters (names as in \code{coef(object)}); default all.
#' @param level Confidence level.
#' @param type The interval, from the bootstrap draws \eqn{\theta^*} and the
#'   estimate \eqn{\hat\theta}; \eqn{q_p} is the \eqn{p} quantile of the
#'   draws and \eqn{a = (1 - level)/2}:
#'   \describe{
#'     \item{\code{"percentile"} (the default)}{\eqn{[q_a, q_{1-a}]}. Assumes
#'       a transformation exists that makes the estimator's distribution
#'       symmetric about the truth, with no bias.}
#'     \item{\code{"basic"}}{\eqn{[2\hat\theta - q_{1-a}, 2\hat\theta - q_a]}.
#'       Assumes \eqn{\hat\theta - \theta} is distributed as
#'       \eqn{\theta^* - \hat\theta}; corrects a bias the draws reproduce,
#'       and doubles one the replicates add.}
#'     \item{\code{"normal"}}{\eqn{\hat\theta \pm z_{1-a} \cdot sd(\theta^*)}.
#'       Assumes a normal, unbiased estimator; uses only the draws' spread.
#'       \code{"approx"}, the earlier name, is accepted as a synonym.}
#'     \item{\code{"bc"}}{Bias-corrected percentile: \eqn{[q_{p_1}, q_{p_2}]},
#'       \eqn{p_{1,2} = \Phi(2 z_0 \pm z_{1-a})}, \eqn{z_0 = \Phi^{-1}} of the
#'       share of draws below \eqn{\hat\theta} (a tie counts one half).
#'       Assumes a normalising transformation with a constant bias; no
#'       acceleration (BCa) term.}
#'   }
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate
#'   (default \code{TRUE}); see \code{\link{evinf_control}}.
#' @param ... Unused.
#' @return A two-column matrix.
#' @section Coverage:
#' In a simulation on the \code{sim_evzinb} design (100 data sets of
#' \eqn{n = 1000}, 100 replicates, the true model, 90\% intervals; rounds
#' 13i and 13j, \code{dev/round13i}, \code{dev/round13j}), the percentile
#' intervals cover 0.86 on average over the 13 coefficients and the normal
#' intervals 0.88; at \eqn{n = 3000}, 0.87 and 0.90; with a 10\%
#' extreme-value share, 0.87 and 0.89. The count component is about nominal.
#' The bootstrap spread of the zero- and extreme-value-state coefficients is
#' 90--102\% of the estimator's (83--102\% at \eqn{n = 3000}, where that
#' estimate has a Monte-Carlo error of about 10\%).
#'
#' Before round 13j these intervals were narrower: each replicate starts at
#' the full-sample estimate and stopped once no parameter changed by more
#' than 0.01 in an EM step, which in the zero and extreme-value directions
#' is before it has moved far enough. The spread was then 76--82\% of the
#' estimator's at \eqn{n = 1000} and 65--79\% at \eqn{n = 3000}, and mean
#' coverage 0.84 and 0.82 (percentile). The default \code{max.diff.par} is
#' now \code{1e-3} (see \code{\link{evinf_control}}); replicates then
#' recover 96--99\% of the spread of replicates converged to \code{1e-4},
#' and coverage equals theirs. \code{convergence = "loglik_rel"} recovers
#' over 99\% at 1.35--1.45 times the default's bootstrap time. More
#' replicates, a
#' fresh \eqn{C_{EV}} search in each replicate, or a tighter full-sample fit
#' add nothing.
#'
#' What remains below nominal is mostly the Pareto intercept: the estimator
#' is biased upwards (+0.08 at \eqn{n = 1000}, 0.4 standard errors; +0.06 at
#' \eqn{n = 3000}), which no interval type removes; its percentile coverage
#' is 0.81 (0.72 at \eqn{n = 3000}). \code{"normal"} covers best overall;
#' \code{"basic"} and \code{"bc"} do not improve on \code{"percentile"}.
#' With a thin extreme-value component (about 50 rows in that state here),
#' read the zero and extreme-value intervals as somewhat too narrow.
#'
#' For an \code{evinf_family(ev = "gpd")} fit, a replicate whose GPD scale
#' ends at \code{kappa_floor} or \code{kappa_ceiling} (see
#' \code{\link{evinf_control}}) is usable, but the bound truncates the
#' bootstrap distribution of the scale and shape coefficients. When more than
#' 10\% of the usable replicates sit at a bound, \code{confint()},
#' \code{tidy(confint = "bootstrapped")}, \code{summary()} and
#' \code{predict(type = "ev_params", confint = TRUE)} print a note naming the
#' bound and the share (round 15b).
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here; the ascent keeps this example fast.
#' # The default tolerance is kept: it is what calibrates the intervals (see
#' # Coverage). Use a few hundred replicates in an analysis.
#' m <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 15,
#'             boot_seed = 1, control = evinf_control(c_search = "ascent"))
#' # the Pareto shape (alpha_nb) and the threshold (c_ev) are in coef()/confint()
#' confint(m, parm = c("count_x1", "alpha_nb", "c_ev"))
#' }
#' @export
confint.evzinb <- function(object, parm, level = 0.95,
                           type = c("percentile", "basic", "normal", "bc"),
                           exclude_degenerate = TRUE, ...) {
  # round13i B1: "approx", the earlier name, is "normal".
  if (identical(type, "approx")) {
    type <- "normal"
  }
  type <- match.arg(type)
  est <- coef(object, "all")
  m <- evinf_boot_coef_matrix(object, exclude_degenerate)
  if (missing(parm) || is.null(parm)) {
    parm <- names(est)
  }
  a <- (1 - level) / 2
  labs <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")

  ci <- evinf_boot_interval(est[parm], m[, parm, drop = FALSE], level, type)
  colnames(ci) <- labs
  rownames(ci) <- parm
  # round15b B1 (D20): a gpd fit with many replicates at a scale bound.
  if (evinf_is_gpd(object)) {
    evinf_bound_message(object, exclude_degenerate)
  }
  ci
}

#' @rdname confint.evzinb
#' @export
confint.evinb <- function(object, parm, level = 0.95,
                          type = c("percentile", "basic", "normal", "bc"),
                          exclude_degenerate = TRUE, ...) {
  confint.evzinb(object, parm = parm, level = level, type = type,
                 exclude_degenerate = exclude_degenerate, ...)
}


# --- logLik / nobs / formula / terms / model.frame ------------------------

#' logLik / nobs / model.frame / formula / terms for evzinb / evinb models
#'
#' @param object A fitted model.
#' @param formula A fitted model (for the \code{formula} method).
#' @param component Which component (\code{"count"} by default) for
#'   \code{formula()} / \code{terms()}.
#' @param x A fitted model (for the \code{terms} method).
#' @param ... Unused.
#' @return As for the corresponding \pkg{stats} generic. \code{logLik()} carries
#'   \code{df = length(object$par.all)} and \code{nobs}, so \code{AIC()} /
#'   \code{BIC()} work and match \code{object$AIC} / \code{object$BIC}.
#' @name evinf-s3-accessors
#' @export
logLik.evzinb <- function(object, ...) {
  structure(object$log.lik,
            df = length(object$par.all),
            nobs = evinf_nobs(object),
            class = "logLik")
}
#' @rdname evinf-s3-accessors
#' @export
logLik.evinb <- logLik.evzinb

#' @rdname evinf-s3-accessors
#' @export
nobs.evzinb <- function(object, ...) evinf_nobs(object)
#' @rdname evinf-s3-accessors
#' @export
nobs.evinb <- function(object, ...) evinf_nobs(object)

#' @rdname evinf-s3-accessors
#' @export
model.frame.evzinb <- function(formula, ...) formula$data$data
#' @rdname evinf-s3-accessors
#' @export
model.frame.evinb <- function(formula, ...) formula$data$data

.evinf_formula_slot <- c(count = "formula_nb", zero = "formula_zi",
                         evi = "formula_evi", pareto = "formula_pareto",
                         scale = "formula_scale")

#' @rdname evinf-s3-accessors
#' @export
formula.evzinb <- function(x, component = "count", ...) {
  component <- normalize_component(component,
    evinf_component_choices(x, c("count", "zero", "evi", "pareto")))
  x$formulas[[.evinf_formula_slot[[component]]]]
}
#' @rdname evinf-s3-accessors
#' @export
formula.evinb <- function(x, component = "count", ...) {
  component <- normalize_component(component,
    evinf_component_choices(x, c("count", "evi", "pareto")))
  x$formulas[[.evinf_formula_slot[[component]]]]
}

#' @rdname evinf-s3-accessors
#' @export
terms.evzinb <- function(x, component = "count", ...) {
  component <- normalize_component(component,
    evinf_component_choices(x, c("count", "zero", "evi", "pareto")))
  x$terms[[switch(component, count = "nb", zero = "zi", evi = "evi",
                  pareto = "pareto", scale = "scale")]]
}
#' @rdname evinf-s3-accessors
#' @export
terms.evinb <- function(x, component = "count", ...) {
  component <- normalize_component(component,
    evinf_component_choices(x, c("count", "evi", "pareto")))
  x$terms[[switch(component, count = "nb", evi = "evi", pareto = "pareto",
                  scale = "scale")]]
}


# --- fitted / residuals / simulate ---------------------------------------

#' Fitted values, residuals and simulations from an evzinb / evinb model
#'
#' @param object A fitted model.
#' @param type For \code{fitted()}, one of \code{"harmonic"}, \code{"explog"},
#'   \code{"counts"}, \code{"pareto_alpha"}. For \code{residuals()},
#'   \code{"response"} (\eqn{y - } harmonic prediction) or \code{"quantile"}
#'   (randomized quantile residuals from the mixture CDF).
#' @param seed Optional RNG seed for the randomized quantile residuals /
#'   \code{simulate()}. If given, the caller's RNG state is restored on exit
#'   (the seed only affects this call's draws).
#' @param nsim Number of simulated response vectors.
#' @param newdata Optional data to simulate for, or (round10 I.2, for
#'   \code{residuals()}) to compute residuals for instead of the estimation
#'   data; the response column (named by the count formula's left-hand side)
#'   must be present.
#' @param ... For \code{fitted()}, forwarded to \code{predict()} (round11 A4:
#'   e.g. \code{clamp_alpha_pl} for \code{type = "explog"}); unused otherwise.
#' @return \code{fitted()} / \code{residuals()} return a numeric vector;
#'   \code{simulate()} a data frame with columns \code{sim_1}, \code{sim_2},
#'   ..., with a \code{"seed"} attribute following the
#'   \code{\link[stats]{simulate}} convention (the given \code{seed}, or, if
#'   none was given, the RNG state before the draws were made).
#' @name evinf-s3-predict
#' @export
fitted.evzinb <- function(object,
                          type = c("harmonic", "explog", "counts", "pareto_alpha"),
                          ...) {
  type <- match.arg(type)
  stats::predict(object, type = type, ...)
}
#' @rdname evinf-s3-predict
#' @export
fitted.evinb <- fitted.evzinb

#' @rdname evinf-s3-predict
#' @export
residuals.evzinb <- function(object, type = c("response", "quantile"),
                             seed = NULL, newdata = NULL, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    y <- object$data$y
  } else {
    resp_name <- all.vars(object$formulas$formula_nb)[1]
    y <- newdata[[resp_name]]
  }
  if (type == "response") {
    return(y - stats::predict(object, newdata = newdata, type = "harmonic"))
  }
  # round10 H.1: shared with evinf_pmf()/evinf_cdf() (R/evinf_pmf.R) -- also
  # clamps alpha_pl (context = "distribution"), which this did not do before
  # this refactor (predict() already clamped for every other type).
  Fy <- evinf_cdf(object, newdata = newdata, y = y)
  Fy1 <- ifelse(y <= 0, 0, evinf_cdf(object, newdata = newdata, y = y - 1))
  Fy <- pmin(pmax(Fy, 0), 1)
  Fy1 <- pmin(pmax(Fy1, 0), Fy)
  # audit0.10 §1.14 (D.6): a seeded draw must not perturb the caller's RNG
  # state -- same preserve-seed helper as evinf_seeded_sample() (B.4/§1.9).
  u <- evinf_with_seed(seed, stats::runif(length(y), Fy1, Fy))
  stats::qnorm(u)
}
#' @rdname evinf-s3-predict
#' @export
residuals.evinb <- residuals.evzinb

# The RNG state to record on the "seed" attribute of simulate()'s result,
# following the stats::simulate() convention (audit0.10 §1.14, D.6): the
# given seed if one was supplied, otherwise the caller's .Random.seed as it
# stood immediately before the draw (so it can be restored later to
# reproduce these draws).
evinf_pre_draw_rng_state <- function(seed) {
  if (!is.null(seed)) {
    return(structure(seed, kind = as.list(RNGkind())))
  }
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1)
  }
  get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
}

#' @rdname evinf-s3-predict
#' @export
simulate.evzinb <- function(object, nsim = 1, seed = NULL, newdata = NULL, ...) {
  rng_state <- evinf_pre_draw_rng_state(seed)
  draws <- evinf_with_seed(seed, revzinb_fit(object, newdata = newdata, n_draws = nsim))
  if (nsim == 1L) {
    draws <- list(draws)
  }
  out <- as.data.frame(draws)
  names(out) <- paste0("sim_", seq_len(nsim))
  attr(out, "seed") <- rng_state
  out
}
#' @rdname evinf-s3-predict
#' @export
simulate.evinb <- function(object, nsim = 1, seed = NULL, newdata = NULL, ...) {
  rng_state <- evinf_pre_draw_rng_state(seed)
  draws <- evinf_with_seed(seed, revinb_fit(object, newdata = newdata, n_draws = nsim))
  if (nsim == 1L) {
    draws <- list(draws)
  }
  out <- as.data.frame(draws)
  names(out) <- paste0("sim_", seq_len(nsim))
  attr(out, "seed") <- rng_state
  out
}


# --- update --------------------------------------------------------------

#' Update and re-fit an evzinb / evinb model
#'
#' @param object A fitted model (must carry \code{object$call}).
#' @param formula_nb.,formula_zi.,formula_evi.,formula_pareto. Optional
#'   \code{\link[stats]{update.formula}}-style changes per component, e.g.
#'   \code{formula_pareto. = . ~ . - x3}. Each component is updated against
#'   its \emph{own current} formula (the one the fitted object actually used,
#'   whether the user supplied it or it was inherited from \code{formula_nb}
#'   when \code{NULL}). Changing \code{formula_nb.} does not propagate to a
#'   component formula that was originally left \code{NULL} and inherited
#'   from it -- that component keeps whatever formula it was fitted with;
#'   pass that component's own \code{formula_*.} explicitly to change it too.
#' @param ... Other arguments of \code{\link{evzinb}} / \code{\link{evinb}} to
#'   change.
#' @param formula_scale. For an \code{evinf_family(ev = "gpd")} fit, an optional
#'   \code{\link[stats]{update.formula}}-style change to \code{formula_scale}
#'   (round 15 F5). A gpd fit's refit keeps its family, scale formula and
#'   \code{kappa_floor}/\code{kappa_ceiling}.
#' @param evaluate If \code{TRUE} (default) re-fit; otherwise return the updated call.
#'
#' @details If \code{object}'s candidate range for \eqn{C_{EV}} was itself
#'   data-driven (\code{control$c.lim} was \code{NULL} at the original fit;
#'   see \code{object$c_lim_default}), and \code{data} is one of the arguments
#'   being changed, \code{control$c.lim} and \code{control$init.C} are reset to
#'   \code{NULL} so they are re-resolved from the new data (with the usual
#'   message) instead of silently reusing the range chosen for the old data. A
#'   \code{c.lim} the user pinned explicitly is always kept as-is.
#'
#'   Weights are kept. A weights column is reused by name. Weights passed as
#'   a numeric vector (\code{weights = w}) are re-evaluated as the expression
#'   \code{w} where \code{update()} is called, as \code{data} is; if
#'   \code{w} cannot be found there, \code{update()} stops and names it
#'   (pass \code{weights =} explicitly). It never refits unweighted.
#' @return The updated fit, or the call.
#' @export
update.evzinb <- function(object, formula_nb., formula_zi., formula_evi.,
                          formula_pareto., ..., formula_scale., evaluate = TRUE) {
  evinf_update_impl(object,
                    if (!missing(formula_nb.)) formula_nb.,
                    if (!missing(formula_zi.)) formula_zi.,
                    if (!missing(formula_evi.)) formula_evi.,
                    if (!missing(formula_pareto.)) formula_pareto.,
                    list(...), evaluate, parent.frame(),
                    f_scale = if (!missing(formula_scale.)) formula_scale.)
}

#' @rdname update.evzinb
#' @export
update.evinb <- function(object, formula_nb., formula_evi., formula_pareto.,
                         ..., formula_scale., evaluate = TRUE) {
  evinf_update_impl(object,
                    if (!missing(formula_nb.)) formula_nb.,
                    NULL,
                    if (!missing(formula_evi.)) formula_evi.,
                    if (!missing(formula_pareto.)) formula_pareto.,
                    list(...), evaluate, parent.frame(),
                    f_scale = if (!missing(formula_scale.)) formula_scale.)
}

evinf_update_impl <- function(object, f_nb, f_zi, f_evi, f_pareto,
                              extras, evaluate, env, f_scale = NULL) {
  cl <- object$call
  if (is.null(cl)) {
    stop("This model carries no stored call; refit with evinf >= 0.10.0.",
         call. = FALSE)
  }
  is_zinb <- inherits(object, "evzinb")
  cl[[1L]] <- if (is_zinb) quote(evinf::evzinb) else quote(evinf::evinb)

  # data: keep the user's original expression and evaluate the call in a child
  # of `env`; fall back to the embedded data frame (bound to `.evinf_data`) only
  # when that expression can no longer be resolved (audit N6). Either way the
  # refitted object's $call$data is an expression, never a data frame.
  eval_env <- new.env(parent = env)
  eval_env$.evinf_data <- object$data$data
  data_expr <- cl$data
  can_eval <- !is.null(data_expr) &&
    is.data.frame(tryCatch(eval(data_expr, env), error = function(e) NULL))
  if (!can_eval) {
    cl$data <- quote(.evinf_data)
  }

  cl$control <- object$control
  # audit0.10 §1.9/§1.11: c.lim / init.C were resolved from the OLD data
  # (evinf_resolve_c()); if the range was itself data-driven (not pinned by
  # the user) and the data is changing, reset them to NULL so the refit
  # re-resolves a range for the NEW data instead of silently reusing the old
  # one. A user-pinned c.lim is always kept.
  if (isTRUE(object$c_lim_default) && "data" %in% names(extras)) {
    cl$control$c.lim <- NULL
    cl$control$init.C <- NULL
  }
  cl$block <- object$block
  # round9 F: reuse the time column name and the resolved bootstrap scheme /
  # block length, same as block.
  cl$time <- object$time
  cl$bootstrap_scheme <- object$bootstrap_scheme
  cl$block_length <- object$block_length
  # round9 D.2: reuse the weights column name, same as block.
  if (!is.null(object$weights_col) && !identical(object$weights_col, ".evinf_weights")) {
    cl$weights <- object$weights_col
  }
  # round13i C1: a raw weights = <numeric vector> was injected under the
  # reserved column `.evinf_weights`, which a fresh evaluation of `data`
  # does not have, and update() refitted unweighted, silently (genevzinb2:
  # log-likelihood -400.39 -> -255.65). Re-evaluate the user's expression
  # ($weights_expr, round13h A2) where update() is called, as for `data`;
  # with the embedded data (the fallback above) the column is there. If the
  # expression cannot be evaluated, stop and name it.
  if (identical(object$weights_col, ".evinf_weights") && !"weights" %in% names(extras)) {
    cl$weights <- evinf_update_weights(object, cl, env,
                                       new_data = "data" %in% names(extras))
  }

  chg <- function(component, change) {
    old <- object$formulas[[.evinf_formula_slot[[component]]]]
    if (is.null(change)) old else stats::update.formula(old, change)
  }
  cl$formula_nb <- chg("count", f_nb)
  if (is_zinb) {
    cl$formula_zi <- chg("zero", f_zi)
  }
  cl$formula_evi <- chg("evi", f_evi)
  cl$formula_pareto <- chg("pareto", f_pareto)
  # round15 F5: an ev = "gpd" fit refits with its resolved family and scale
  # formula (kappa_floor / kappa_ceiling travel in cl$control above). A
  # Pareto fit's call is unchanged.
  if (evinf_is_gpd(object)) {
    cl$family <- object$family
    cl$formula_scale <- chg("scale", f_scale)
  } else if (!is.null(f_scale)) {
    stop("update(): `formula_scale.` needs an evinf_family(ev = \"gpd\") fit.",
         call. = FALSE)
  }

  for (nm in names(extras)) {
    cl[[nm]] <- extras[[nm]]
  }
  if (evaluate) eval(cl, eval_env) else cl
}

# round13i C1: the `weights` of update()'s call for a model fitted with a raw
# numeric weights vector. With the model's embedded data (its `data`
# expression no longer resolves, and no new `data`), the reserved column
# carries the weights; otherwise the user's expression ($weights_expr), which
# must evaluate where update() is called.
evinf_update_weights <- function(object, cl, env, new_data = FALSE) {
  if (!new_data && identical(cl$data, quote(.evinf_data))) {
    return(".evinf_weights")
  }
  expr <- object$weights_expr
  if (is.null(expr)) {
    stop("update(): this model was fitted with `weights =` a numeric vector, ",
         "and does not record the expression (it was fitted before evinf ",
         "1.0.0). Pass `weights =` to update() explicitly.", call. = FALSE)
  }
  ok <- tryCatch({
    eval(expr, env)
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(ok)) {
    stop("update(): the model was fitted with `weights = ",
         paste(deparse(expr), collapse = " "), "`, which cannot be evaluated ",
         "where update() is called (", ok, "). Pass `weights =` to update() ",
         "explicitly, or call update() where `",
         paste(deparse(expr), collapse = " "), "` exists.", call. = FALSE)
  }
  expr
}
