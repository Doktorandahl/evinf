#' Model family for evzinb() / evinb() (round9 E.0)
#'
#' Specifies the distributional family of the count state (\code{count}) and
#' of the zero state (\code{zero}). One object, so later additions (a
#' truncated-count state, a geometric count) do not add more arguments to
#' \code{\link{evzinb}()} / \code{\link{evinb}()}.
#'
#' @details \strong{Sign convention against \code{pscl}} (round10 0.9,
#'   review §7): for \code{zero = "hurdle"}, \code{\link[pscl]{hurdle}}'s
#'   zero-hurdle component models \eqn{P(Y > 0)}, while evinf's zero-state
#'   coefficients model \eqn{P(\text{zero state})} directly -- so a fitted
#'   \code{evzinb(family = evinf_family(zero = "hurdle"))} model's zero
#'   coefficients (\code{Beta.multinom.ZC}) are the exact negatives of the
#'   corresponding \code{pscl::hurdle(..., dist = "negbin")} zero
#'   coefficients, everything else about the fit being equal (verified in
#'   \code{test-hurdle.R}). \code{\link{compare_models}(hurdle_comparison =
#'   TRUE)} fits exactly that \code{pscl::hurdle()} competitor; \code{tidy()}/
#'   \code{coefficient_extractor()} on its \code{$hurdle} slot report the
#'   zero component negated onto this same \eqn{P(\text{zero state})} scale
#'   (round13 C1), so a side-by-side coefficient table reads directly --
#'   \code{coef(cmp$hurdle$full_run)} gives \code{pscl}'s own, unnegated,
#'   coefficients. See its \code{hurdle_comparison} argument for the same
#'   sign-convention note. This is a clean
#'   reparameterisation because a
#'   hurdle's zero state owns every zero outright. \code{zero = "mixture"}
#'   (the default) has no such simple relationship to
#'   \code{\link[pscl]{zeroinfl}}'s zero-inflation coefficients: a mixture's
#'   zeros can also arise from the count state, so the two models' zero
#'   components are not a reparameterisation of each other.
#'
#' @param count \code{"nbinom"} (the default; a negative-binomial count
#'   state) or \code{"poisson"} (a Poisson count state -- \code{Alpha.NB} is
#'   dropped entirely: not in \code{par.all}, not in \code{coef()}/
#'   \code{vcov()}/\code{confint()}/\code{tidy()}, shown as absent (not
#'   \code{NA}) in \code{summary()}/\code{glance()}).
#' @param zero \code{"mixture"} (the default; the existing zero-inflation
#'   mixture, where a zero can come from either the zero state or the count
#'   state) or \code{"hurdle"} (the zero state owns every zero and the count
#'   state is zero-truncated; \code{evzinb()} only -- \code{evinb()} has no
#'   zero state to hurdle over and errors if asked for one).
#' @param ev The extreme-value state's distribution above \eqn{C_{EV}}:
#'   \code{"pareto"} (the default; the discretised Pareto with
#'   \eqn{P(Y \ge y) = (C_{EV} / y)^{\alpha}}) or \code{"gpd"} (a discretised
#'   generalized Pareto, \eqn{P(Y \ge y) = (\kappa / (y - C_{EV} +
#'   \kappa))^{\alpha}}, with a scale \eqn{\kappa = C_{EV} \exp(z'\delta)}
#'   modelled by \code{formula_scale} in \code{\link{evzinb}()} /
#'   \code{\link{evinb}()}; \eqn{\delta = 0} is the Pareto model).
#'   \code{"gpd"} is \strong{experimental} in evinf 1.1.0; see the section
#'   below.
#'
#' @section The generalized Pareto EV state (\code{ev = "gpd"}, evinf 1.1.0):
#'   \strong{The model.} Above the threshold \eqn{u = C_{EV}} the EV state
#'   is a discretised generalized Pareto,
#'   \deqn{P(Y \ge y \mid EV, x_i) = \left(\frac{\kappa_i}{y - u +
#'   \kappa_i}\right)^{\alpha_i}, \quad y \ge u,}
#'   with the shape \eqn{\alpha_i = \exp(x_i'\beta_{PL})}
#'   (\code{formula_pareto}, as for the Pareto) and the scale
#'   \eqn{\kappa_i = u \exp(z_i'\delta + \mathrm{offset}_i)}
#'   (\code{formula_scale}, intercept-only by default; component
#'   \code{"scale"} in \code{coef()}/\code{tidy()}, block \code{Beta.Scale}).
#'   In extreme-value notation the shape is \eqn{\xi = 1/\alpha} and the scale
#'   \eqn{\sigma = \kappa/\alpha}; \code{predict(type = "ev_params")} returns
#'   all of them per row.
#'
#'   \strong{A deliberate restriction: \eqn{\xi > 0}.} The log link on
#'   \eqn{\alpha} keeps \eqn{\xi = 1/\alpha > 0}: a bounded tail
#'   (\eqn{\xi < 0}) and an exactly exponential one (\eqn{\xi = 0}) are
#'   excluded. That is substantively right for counts such as fatalities, and
#'   it avoids the non-regular likelihood of a support endpoint that depends
#'   on the parameters. The exponential tail is reached only as a limit
#'   (\eqn{\kappa \to \infty} with \eqn{\alpha/\kappa} fixed), and
#'   \code{kappa_ceiling} is where a fit stops near it (see the bounds
#'   below).
#'
#'   \strong{Nesting.} At \eqn{\delta = 0}, \eqn{\kappa_i = u} and the
#'   survivor is \eqn{(u/y)^{\alpha_i}}: the Pareto EV state of
#'   \code{ev = "pareto"}, exactly, so \eqn{\beta_{PL}} keeps its meaning and
#'   \code{\link{lr_test}(restrict = "pure_pareto")} tests the Pareto against
#'   the generalized Pareto.
#'
#'   \strong{What the coefficients mean.} In continuous approximation the
#'   EV state's exceedance quantiles are
#'   \deqn{y_p - u = \kappa_i \left[(1 - p)^{-1/\alpha_i} - 1\right].}{y_p - u = kappa_i [(1 - p)^(-1/alpha_i) - 1].}
#'   A one-unit change in a covariate acts as follows:
#'   \tabular{lll}{
#'     block \tab effect \tab analogy \cr
#'     \eqn{\delta_k} (scale, \code{formula_scale}) \tab multiplies \emph{every} exceedance quantile \eqn{y_p - u}, and the mean excess at \eqn{u}, by \eqn{\exp(\delta_k)}, holding \eqn{\alpha} fixed \tab an accelerated-failure-time effect on the excess: events above the threshold are uniformly, proportionally larger \cr
#'     \eqn{\beta_{PL,k}} (tail, \code{formula_pareto}) \tab multiplies \eqn{\alpha} by \eqn{\exp(\beta_{PL,k})}; the effect on quantiles grows with \eqn{p}, so it moves catastrophic events much more than moderately large ones \tab as in the Pareto model, now net of scale \cr
#'   }
#'   This splits "does X make extreme events worse?" into two questions:
#'   \emph{are extreme events bigger across the board} (the scale), and
#'   \emph{are catastrophic events more likely relative to merely large ones}
#'   (the tail)? The Pareto model can only answer the second, and absorbs any
#'   answer to the first into it.
#'
#'   \strong{The mean-excess reading.} For \eqn{\alpha > 1}, the EV state's
#'   mean excess over a level \eqn{v \ge u} is
#'   \deqn{E[Y - v \mid Y > v, EV] = \frac{\kappa + v - u}{\alpha - 1}.}{E[Y - v | Y > v, EV] = (kappa + v - u) / (alpha - 1).}
#'   Under the Pareto (\eqn{\kappa = u}) the mean-excess line
#'   \eqn{v/(\alpha - 1)} runs through the origin; the generalized Pareto lets
#'   it have a non-zero intercept. The scale intercept \eqn{\delta_0} thus
#'   tests whether the mean-excess line runs through the origin, a quantity
#'   familiar from mean-excess plots.
#'
#'   \strong{Reading the scale level.} \eqn{\kappa/C_{EV}} sets how fast the
#'   tail settles into its power law above the threshold:
#'   \tabular{lll}{
#'     \eqn{\kappa / C_{EV}} \tab survivor on log-log axes \tab reading \cr
#'     \eqn{= 1} (\eqn{\delta = 0}) \tab a straight line from \eqn{C_{EV}} \tab the Pareto: the power law starts at the threshold \cr
#'     \eqn{< 1} \tab falls steeply just above \eqn{C_{EV}}, then straightens \tab many EV-state values near the threshold, more mass at \eqn{C_{EV}} itself \cr
#'     \eqn{> 1} \tab flat just above \eqn{C_{EV}}, steepening later \tab EV-state values spread well above the threshold before the power law takes over \cr
#'     large (at \code{kappa_ceiling}) \tab bending down throughout \tab close to a geometric (exponential) tail, rate \eqn{\alpha/\kappa}: no power law in range \cr
#'   }
#'   The median excess over \eqn{C_{EV}} in the EV state is
#'   \eqn{\kappa_i(2^{1/\alpha_i} - 1)}, proportional to \eqn{\kappa_i}. The
#'   shape \eqn{\alpha_i} still governs the far tail (moments exist below
#'   \eqn{\alpha_i}). \code{plot(type = "ev_survival")} draws the fitted
#'   survivor against the data.
#'
#'   \strong{Bounds on the scale.} \code{\link{evinf_control}(kappa_floor =
#'   0.1)} keeps \eqn{\kappa_i \ge 0.1\, C_{EV}}: as \eqn{\kappa \to 0} the EV
#'   state collapses onto a spike at \eqn{C_{EV}}
#'   (\eqn{P(Y = C_{EV} \mid EV) = 1 - (\kappa/(\kappa + 1))^{\alpha} \to 1}),
#'   which the likelihood can chase on a heaped threshold value; the floor
#'   caps that mass (about 0.17 at \eqn{C_{EV} = 50}, \eqn{\alpha = 1}).
#'   \code{kappa_ceiling = 1e3} keeps \eqn{\kappa_i \le 1000\, C_{EV}}: with
#'   \eqn{\alpha/\kappa} fixed and \eqn{\kappa \to \infty} the generalized
#'   Pareto tends to a geometric tail, which this parametrisation reaches only
#'   as a limit, so without a bound the fit drifts along it. Both bounds are
#'   relative to \eqn{C_{EV}} and bind on the exceedances only, the rows with
#'   \eqn{y_i \ge C_{EV}} (in a bootstrap replicate, the resample's, with
#'   their multiplicity): only they carry EV-state likelihood. A row below
#'   \eqn{C_{EV}} never enters the EV likelihood, so its \eqn{\kappa_i} is an
#'   extrapolation of the scale's covariates; bounding it would let the
#'   covariate values of rows the EV state does not see truncate the scale
#'   coefficients. (Until round 15b every row was bounded: on \code{hks} with
#'   \code{formula_scale = ~ log1p(troopLag)}, 57\% of the usable bootstrap
#'   replicates then sat at the ceiling, every one of them through one to
#'   four rows below \eqn{C_{EV}} with the largest troop deployments.)
#'   \code{predict()} does not clamp such rows; \code{\link{check_evinf}()}
#'   counts them. A fit at either bound is converged and usable, and
#'   \code{check_evinf()}, \code{glance()} and \code{summary()} report it;
#'   when more than 10\% of the usable bootstrap replicates sit at a bound,
#'   the bootstrap intervals say so (see \code{\link{confint.evzinb}}).
#'
#'   \strong{The jump at the threshold is kept.} The model is a mixture, not
#'   a splice: the count state has mass above \eqn{C_{EV}} too, and the jump
#'   of the mixture's pmf at \eqn{C_{EV}} is the EV state's mass at its lower
#'   edge, \eqn{\pi_{EV} f_{EV}(C_{EV})}, for a Pareto and a generalized Pareto
#'   alike. The jump is kept because it is what identifies \eqn{C_{EV}} in the
#'   profile, and what distinguishes the EV state from the count state's
#'   tail. (A spliced model, with every observation above the threshold in
#'   the tail and the density continuous there, would give up the EV state
#'   and its covariate-dependent membership; a smooth-onset EV state is a
#'   larger redesign.) As a consequence \code{ev = "pareto"} reproduces evinf
#'   1.0.0 exactly and the states keep the meaning they have in the Pareto
#'   model.
#'
#'   \strong{Status: experimental.} \code{print()} marks a gpd fit as such.
#'   Its estimation, prediction, simulation, inference and diagnostics are
#'   complete and tested, but the defaults (the bounds, the intercept-only
#'   scale, the \eqn{C_{EV}} search) have been checked on simulations and
#'   \code{hks} only; they may change in a later release as experience with
#'   real data accumulates. The scale and \eqn{C_{EV}} trade off against each
#'   other, so a gpd fit's \eqn{C_{EV}} profile is flatter than the Pareto's
#'   (\code{check_evinf()} flags a flat one), and the bootstrap intervals of a
#'   gpd fit undercover somewhat (see the next section, and \code{ci_type} in
#'   \code{\link{tidy.evzinb}}). The default family stays
#'   \code{ev = "pareto"}.
#'
#' @section When to use \code{ev = "gpd"}:
#'   The numbers below come from the package's own simulations (rounds 14,
#'   15 and 15b; \code{inst/sim/round15_gpd_sim.R}) and from \code{hks}; they
#'   describe those designs, not every data set.
#'
#'   \strong{The scale is weakly identified with few EV-state observations.}
#'   Design: \code{\link{evinf_bench_data}(n, ev = "gpd")}, \eqn{C_{EV} = 50},
#'   shape \eqn{\beta_{PL} = (0.6, 0.15)} on \code{x1}, scale
#'   \eqn{\delta = (0.5, 0.4)} on \code{x2}, fitted with the default profile
#'   search, 200 replicates, 95\% bootstrap intervals. At \eqn{n = 2000}
#'   (about 96 EV-state observations) the shape and scale intercepts were
#'   biased upward by +0.22 and +0.24 on average (medians +0.09 and +0.11),
#'   and percentile intervals covered them in 0.835 and 0.87 of replicates,
#'   the scale slope in 0.91; \code{"normal"} intervals covered 0.955, 0.965
#'   and 0.92. At \eqn{n = 10000} (about 470) the intercepts' bias was +0.04
#'   and +0.06, and normal intervals covered 0.925--0.97 (percentile
#'   0.87--0.925; round 15, before the bounds moved to the exceedances, which
#'   changed the \eqn{n = 2000} figures by at most 0.015).
#'
#'   \strong{An unneeded scale costs precision.} On data from the Pareto
#'   model (the same design with \eqn{\delta = 0}, \eqn{n = 2000}), a gpd fit
#'   with \code{formula_scale = ~ 1} biased the shape intercept by +0.20
#'   (percentile coverage 0.86), against +0.01 (0.93) for the Pareto fit.
#'
#'   \strong{A covariate on the scale needs many exceedances.} On \code{hks}
#'   (about 100 observations at or above \eqn{C_{EV} = 195}),
#'   \code{formula_scale = ~ log1p(troopLag)} gives a scale slope of 1.18, but
#'   in 54\% of the usable bootstrap replicates the slope runs on (median
#'   3.1) until one to four exceedances with the largest deployments reach
#'   \code{kappa_ceiling}; the bootstrap intervals then say so.
#'
#'   \strong{Suggested order.} Fit the Pareto model first; test it with
#'   \code{\link{lr_test}(m_gpd, restrict = "pure_pareto")}, whose size was
#'   0.065--0.070 at a nominal 5\% in the null design above (somewhat
#'   liberal); add covariates to the scale only with many exceedances; and
#'   prefer \code{"normal"} bootstrap intervals (\code{type} in
#'   \code{\link{confint.evzinb}()}, \code{ci_type} in \code{tidy()}), which
#'   covered closer to nominal than \code{"percentile"} in these
#'   simulations.
#'
#'
#' @return An object of class \code{"evinf_family"}: a list with elements
#'   \code{count}, \code{zero} and \code{ev}.
#' @export
#'
#' @examples
#' evinf_family()
#' evinf_family(count = "poisson")
#' evinf_family(ev = "gpd")
#'
#' \donttest{
#' # A generalized Pareto EV state with an intercept-only scale.
#' data(sim_evzinb)
#' m_gpd <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE,
#'                 family = evinf_family(ev = "gpd"),
#'                 control = evinf_control(c_search = "ascent"))
#' coef(m_gpd, component = "scale")
#' head(predict(m_gpd, type = "ev_params"))
#' lr_test(m_gpd, restrict = "pure_pareto")
#' }
evinf_family <- function(count = c("nbinom", "poisson"),
                         zero = c("mixture", "hurdle"),
                         ev = c("pareto", "gpd")) {
  count <- match.arg(count)
  zero <- match.arg(zero)
  ev <- match.arg(ev)
  structure(list(count = count, zero = zero, ev = ev), class = "evinf_family")
}

# evzinb()/evinb()'s family = argument accepts an evinf_family() object or a
# plain string (shorthand for evinf_family(count = string)).
evinf_resolve_family <- function(family) {
  if (inherits(family, "evinf_family")) {
    return(family)
  }
  if (is.character(family) && length(family) == 1L) {
    return(evinf_family(count = family))
  }
  stop(
    "`family` must be an evinf_family() object or a single string naming ",
    "the count family (\"nbinom\" or \"poisson\").", call. = FALSE
  )
}

# Integer codes for the C++ side (round9 E.1/E.2): 0 = nbinom/mixture (the
# default, reproducing today's model exactly), 1 = poisson/hurdle.
evinf_family_count_code <- function(family) if (family$count == "poisson") 1L else 0L
evinf_family_zero_code <- function(family) if (family$zero == "hurdle") 1L else 0L
# round14 A1: 0 = pareto (the default), 1 = gpd. A family object saved before
# 1.1.0 has no `ev` element and is the Pareto model.
evinf_family_ev_code <- function(family) if (identical(family$ev, "gpd")) 1L else 0L

# round14 A1: is this fit, or this family, the generalized Pareto EV state?
evinf_is_gpd <- function(x) {
  fam <- if (inherits(x, "evinf_family")) x else if (is.list(x)) x$family
  is.list(fam) && identical(fam$ev, "gpd")
}

# round14: the guard that kept a gpd fit out of the functions downstream of
# estimation until they computed its EV state. Round 15 brought every one of
# them to ev = "gpd" and removed each call; the helper stays for a future
# function that cannot take a gpd fit yet. `what` names the function.
evinf_require_pareto <- function(object, what) {
  if (evinf_is_gpd(object)) {
    stop(what, " is not yet supported for ev = \"gpd\" fits (evinf 1.1.0 ",
         "development).", call. = FALSE)
  }
  invisible(object)
}

#' @export
print.evinf_family <- function(x, ...) {
  cat("<evinf_family>\n")
  cat("  count: ", x$count, "\n", sep = "")
  cat("  zero:  ", x$zero, "\n", sep = "")
  cat("  ev:    ", x$ev %||% "pareto", "\n", sep = "")
  invisible(x)
}

# round14 A2: resolve `formula_scale` for evzinb() / evinb(). NULL unless the
# family is ev = "gpd", where NULL means `~ 1`: an intercept-only scale, not
# formula_nb's covariates (decision D3; with the full covariate set on both
# the shape and the scale the two are only weakly identified). offset() is
# allowed (D10). A one-sided formula gets the count formula's response, as
# the other components' do.
evinf_scale_formula <- function(formula_scale, formula_nb, family) {
  if (!evinf_is_gpd(family)) {
    if (!is.null(formula_scale)) {
      stop("`formula_scale` models the scale of a generalized Pareto ",
           "extreme-value state; it needs family = evinf_family(ev = \"gpd\").",
           call. = FALSE)
    }
    return(NULL)
  }
  if (is.null(formula_scale)) {
    formula_scale <- stats::as.formula("~ 1", env = environment(formula_nb))
  }
  if (!inherits(formula_scale, "formula")) {
    stop("`formula_scale` must be NULL or a formula.", call. = FALSE)
  }
  evinf_component_formula(formula_scale, formula_nb, "formula_scale",
                          allow_offset = TRUE)
}

# round14 A3: the starting values of the scale block: control$init.Beta.Scale
# when it has the right length, zeros (the Pareto model) otherwise, as for
# the other blocks.
evinf_init_scale <- function(control, n_sc) {
  v <- control$init.Beta.Scale
  if (is.null(v) || length(v) != n_sc) rep(0, n_sc) else as.numeric(v)
}
