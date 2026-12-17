# Estimation internals: fitted-value bookkeeping.
# See R/em_fit.R for the map of how the em_*.R files fit together.

#' Fitted quantities from a fitted EVZINB / EVINB parameter set
#'
#' Computes, for every observation, the count-component mean \eqn{\mu_{NB}}, the
#' Pareto shape \eqn{\alpha_{PL}}, several summaries of the Pareto tail (mean,
#' median, \eqn{\exp E[\log y]}, \eqn{1/E[1/y]}) and the corresponding
#' state-probability-weighted predictions \eqn{\hat y}. This is the vectorised
#' equivalent of the per-observation loop that used to sit at the end of the EM
#' driver; it is identical for the EVZINB and EVINB models.
#'
#' @param x_obj List of component design matrices (see
#'   \code{\link{em_extend_design}}); its \code{offset.nb} element (or a zero
#'   offset) enters \eqn{\mu_{NB}}.
#' @param par List of estimated parameters with elements \code{Beta.NB} and
#'   \code{Beta.PL}, and \code{Beta.Scale} for an \code{ev = "gpd"} fit
#'   (whose tail summaries are then those of the GPD; round 15 E4).
#' @param props Numeric matrix \eqn{n \times 3} of prior state probabilities
#'   (zero, count, extreme-value), as returned in \code{par.mat$Props}.
#' @param c_ev The estimated extreme-value threshold \eqn{C_{EV}}.
#' @param model Either \code{"evzinb"} or \code{"evinb"}; accepted for interface
#'   stability, but the computation is currently the same for both.
#' @param floor Floor for the Pareto shape used only when computing the
#'   derived tail summaries below (round9 0.1, review §2): \code{exp.E.log.y}
#'   and \code{median.pl.vec} involve \code{exp(1 / alpha.pl.vec)}, which is
#'   \code{Inf} (or absurdly large) once \code{alpha.pl.vec} collapses toward
#'   0. The returned \code{alpha.pl.vec} itself is left unclamped, so callers
#'   (e.g. \code{glance()}'s \code{min_alpha_pl}) still see the true fitted
#'   shape. This runs on every EM fit, including every bootstrap replicate, so
#'   it clamps silently (\code{warn = FALSE}); the collapse is still visible
#'   via \code{glance()}/\code{print()} without warning on every fit.
#'
#' @return A named list with \code{mu.nb.vec}, \code{alpha.pl.vec},
#'   \code{exp.E.log.y}, \code{E.inv.y}, \code{mean.pl.vec}, \code{median.pl.vec},
#'   \code{y.hat.plmedian}, \code{y.hat.plmean}, \code{y.hat.plexpElogy} and
#'   \code{y.hat.pl.E.inv.y}, each a length-\eqn{n} numeric vector.
#'
#' @seealso \code{\link{evzinb}()}, \code{\link{evinb}()}
#' @keywords internal
em_fitted_values <- function(x_obj, par, props, c_ev,
                             model = c("evzinb", "evinb"), floor = 0.01) {
  ext <- em_extend_design(x_obj, nrow(props))

  mu.nb.vec <- as.numeric(exp(ext$nb %*% par$Beta.NB + ext$offset))
  alpha.pl.vec <- as.numeric(exp(ext$pl %*% par$Beta.PL))
  alpha.pl.clamped <- evinf_clamp_alpha_pl(alpha.pl.vec, floor = floor,
                                           context = "em_fitted_values()",
                                           warn = FALSE)
  if (is.null(par$Beta.Scale) || is.null(ext$sc)) {
    exp.E.log.y <- c_ev * exp(1 / alpha.pl.clamped)
    E.inv.y <- alpha.pl.clamped / (c_ev * (alpha.pl.clamped + 1))
    mean.pl.vec <- ifelse(
      alpha.pl.clamped > 1,
      alpha.pl.clamped * c_ev / (alpha.pl.clamped - 1),
      NA_real_
    )
    median.pl.vec <- c_ev * 2^(1 / alpha.pl.clamped)
  } else {
    # round15 E4: the continuous GPD EV state, Y = C_EV + kappa (e^T - 1),
    # T ~ Exp(alpha): mean C_EV + kappa / (alpha - 1), median C_EV + kappa
    # (2^(1/alpha) - 1), and the harmonic / geometric means by quadrature
    # (evinf_gpd_tail_correction()). Each is the Pareto's at kappa = C_EV.
    kappa <- c_ev * exp(drop(ext$sc %*% par$Beta.Scale) + ext$offset_sc)
    exp.E.log.y <- evinf_gpd_explog(c_ev, kappa, alpha.pl.clamped)
    E.inv.y <- 1 / evinf_gpd_harmonic(c_ev, kappa, alpha.pl.clamped)
    mean.pl.vec <- ifelse(
      alpha.pl.clamped > 1,
      c_ev + kappa / (alpha.pl.clamped - 1),
      NA_real_
    )
    median.pl.vec <- c_ev + kappa * expm1(log(2) / alpha.pl.clamped)
  }

  list(
    mu.nb.vec        = mu.nb.vec,
    alpha.pl.vec     = alpha.pl.vec,
    exp.E.log.y      = exp.E.log.y,
    E.inv.y          = E.inv.y,
    mean.pl.vec      = mean.pl.vec,
    median.pl.vec    = median.pl.vec,
    y.hat.plmedian   = props[, 2] * mu.nb.vec + props[, 3] * median.pl.vec,
    y.hat.plmean     = props[, 2] * mu.nb.vec + props[, 3] * mean.pl.vec,
    y.hat.plexpElogy = props[, 2] * mu.nb.vec + props[, 3] * exp.E.log.y,
    y.hat.pl.E.inv.y = props[, 2] * mu.nb.vec + props[, 3] / E.inv.y
  )
}
