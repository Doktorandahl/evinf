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
#'   \strong{Nesting.} At \eqn{\delta = 0}, \eqn{\kappa_i = u} and the
#'   survivor is \eqn{(u/y)^{\alpha_i}}: the Pareto EV state of
#'   \code{ev = "pareto"}, exactly, so \eqn{\beta_{PL}} keeps its meaning and
#'   \code{\link{lr_test}(restrict = "pure_pareto")} tests the Pareto against
#'   the generalized Pareto.
#'
#'   \strong{Reading the scale.} \eqn{\kappa/C_{EV}} sets how fast the tail
#'   settles into its power law above the threshold:
#'   \tabular{lll}{
#'     \eqn{\kappa / C_{EV}} \tab survivor on log-log axes \tab reading \cr
#'     \eqn{= 1} (\eqn{\delta = 0}) \tab a straight line from \eqn{C_{EV}} \tab the Pareto: the power law starts at the threshold \cr
#'     \eqn{< 1} \tab falls steeply just above \eqn{C_{EV}}, then straightens \tab many EV-state values near the threshold, more mass at \eqn{C_{EV}} itself \cr
#'     \eqn{> 1} \tab flat just above \eqn{C_{EV}}, steepening later \tab EV-state values spread well above the threshold before the power law takes over \cr
#'     large (at \code{kappa_ceiling}) \tab bending down throughout \tab close to a geometric (exponential) tail, rate \eqn{\alpha/\kappa}: no power law in range \cr
#'   }
#'   A positive scale coefficient moves a row's exceedances away from the
#'   threshold at a given shape: the median excess over \eqn{C_{EV}} in the
#'   EV state is \eqn{\kappa_i(2^{1/\alpha_i} - 1)}, proportional to
#'   \eqn{\kappa_i}. The shape \eqn{\alpha_i} still governs the far tail
#'   (moments exist below \eqn{\alpha_i}). \code{plot(type = "ev_survival")}
#'   draws the fitted survivor against the data.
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
#'   relative to \eqn{C_{EV}}; a fit at either is converged and usable, and
#'   \code{\link{check_evinf}()}, \code{glance()} and \code{summary()} report
#'   it.
#'
#'   \strong{The jump at the threshold is kept.} The EV state is a mixture
#'   component with positive mass at its lower edge \eqn{C_{EV}}, as in evinf
#'   1.0.0, and the mixture's density can jump there: the EV state is not
#'   spliced onto the count state, and its onset is not smoothed. The
#'   generalized Pareto only changes the EV state's shape above the
#'   threshold, so \code{ev = "pareto"} reproduces 1.0.0 exactly and the
#'   states keep the meaning they have in the Pareto model.
#'
#'   \strong{Status: experimental.} \code{print()} marks a gpd fit as such.
#'   Its estimation, prediction, simulation, inference and diagnostics are
#'   complete and tested, but the defaults (the bounds, the intercept-only
#'   scale, the \eqn{C_{EV}} search) have been checked on simulations and
#'   \code{hks} only; they may change in a later release as experience with
#'   real data accumulates. The scale and \eqn{C_{EV}} trade off against each
#'   other, so a gpd fit's \eqn{C_{EV}} profile is flatter than the Pareto's
#'   (\code{check_evinf()} flags a flat one), and the bootstrap intervals of a
#'   gpd fit undercover somewhat (see \code{ci_type} in
#'   \code{\link{predict.evzinb}}). The default family stays
#'   \code{ev = "pareto"}.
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
