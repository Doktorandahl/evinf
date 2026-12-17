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
#'   \code{\link{evinb}()}; \eqn{\delta = 0} is the Pareto model). \strong{In
#'   development} (evinf 1.1.0): \code{"gpd"} fits estimate, and
#'   \code{coef()}, \code{vcov()}, \code{confint()} and
#'   \code{coefficient_extractor()} report the scale block
#'   (component \code{"scale"}); prediction, simulation, residuals, tests,
#'   tidiers, diagnostics and plots still refuse a \code{"gpd"} fit.
#'
#' @return An object of class \code{"evinf_family"}: a list with elements
#'   \code{count}, \code{zero} and \code{ev}.
#' @export
#'
#' @examples
#' evinf_family()
#' evinf_family(count = "poisson")
#' evinf_family(ev = "gpd")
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

# round14: the functions downstream of estimation (prediction, simulation,
# residuals, state classification, marginal effects, tests, tidiers,
# diagnostics, plots) still compute the Pareto EV state. Until round 15
# brings them to ev = "gpd", they refuse a gpd fit rather than return a
# Pareto-based answer for it. `what` names the function in the message.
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
