#' Log-likelihood profile over the candidate values of C_EV
#'
#' Returns the log-likelihood evaluated at each candidate value of \eqn{C_{EV}}.
#' Use it to judge whether \eqn{C_{EV}} is well identified and whether the
#' candidate range (\code{c.lim}) is wide enough.
#'
#' Under \code{c_search = "ascent"} (see \code{\link{evinf_control}}) this is
#' the \emph{conditional} profile from the final EM iteration: every other
#' parameter is held at its final estimate, so it shows only how \eqn{C_{EV}}
#' trades off given those estimates. Under the default \code{c_search =
#' "profile"} it is the \emph{exact} profile: at each candidate searched, the
#' EM was run to convergence (or to the \code{c_profile_maxit} cap), so the
#' log-likelihood is maximised over every other parameter. Only the
#' candidates the search evaluated are included.
#'
#' @param object A fitted \code{evzinb} / \code{evinb} object.
#' @return A tibble with columns \code{c} and \code{loglik}; under
#'   \code{c_search = "profile"} also \code{converged} (the EM at that
#'   candidate stopped on its tolerance), \code{min_alpha_pl} (the smallest
#'   fitted Pareto shape there), \code{n_ge_C} (observations at or above
#'   it) and \code{capped} (the EM there stopped at the search's
#'   \code{c_profile_maxit} cap, so its log-likelihood is a lower bound) and
#'   \code{abandoned} (the EM there was stopped early, far below the best,
#'   see \code{c_profile_abandon}; also a lower bound). The attribute \code{"type"} is \code{"exact"} or
#'   \code{"conditional"}.
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The profile needs no bootstrap replicates.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE)
#' c_profile(model)
#' }
c_profile <- function(object) {
  if (!inherits(object, c("evzinb", "evinb"))) {
    stop("`object` must be a fitted evzinb / evinb model.", call. = FALSE)
  }
  if (is.null(object$c_profile)) {
    stop("This model does not carry a C_EV profile (refit with evinf >= 0.10.0).",
         call. = FALSE)
  }
  out <- tibble::as_tibble(object$c_profile)
  attr(out, "type") <- object$c_profile_type %||% "conditional"
  out
}

#' Plot the log-likelihood profile over the candidate values of C_EV
#'
#' For an \code{evinf_family(ev = "gpd")} fit whose search stored the Pareto
#' anchor's profile (\code{c_search = "profile"}, round 15), the Pareto
#' model's conditional profile is overlaid as a dotted line: the gap between
#' the two is what the scale \eqn{\kappa} buys at each \eqn{C_{EV}}.
#'
#' @param object A fitted \code{evzinb} / \code{evinb} object.
#' @return A \code{ggplot} object.
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The profile needs no bootstrap replicates.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE)
#' plot_c_profile(model)
#' }
plot_c_profile <- function(object) {
  rlang::check_installed("ggplot2", "for plot_c_profile()")
  prof <- c_profile(object)
  c_ev <- object$coef$C
  on_boundary <- c_ev <= min(prof$c) || c_ev >= max(prof$c)

  exact <- identical(attr(prof, "type"), "exact")

  p <- ggplot2::ggplot(prof, ggplot2::aes(x = .data$c, y = .data$loglik)) +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::geom_vline(xintercept = c_ev, linetype = "dashed") +
    ggplot2::labs(
      x = expression(C[EV]),
      y = if (exact) "profile log-likelihood" else "log-likelihood",
      title = if (exact) {
        "Exact profile log-likelihood for C_EV (c_search = \"profile\")"
      } else {
        "Log-likelihood profile over the candidate range for C_EV"
      },
      subtitle = if (on_boundary) {
        "Warning: the estimate lies on the boundary of c.lim - widen it."
      } else {
        NULL
      }
    ) +
    ggplot2::theme_minimal()
  # round15 G2: an ev = "gpd" profile search stores the Pareto anchor's
  # (conditional) profile; overlay it, dashed, for comparison.
  pp <- object$c_profile_pareto
  if (!is.null(pp) && nrow(pp)) {
    pp <- tibble::as_tibble(pp)[is.finite(pp$loglik), c("c", "loglik")]
    p <- p +
      ggplot2::geom_line(data = pp, linetype = "dotted", colour = "grey40") +
      ggplot2::labs(caption = paste0(
        "Solid: generalized Pareto EV state. Dotted: the Pareto model ",
        "(kappa = C_EV), conditional profile of its anchor ascent."))
  }
  p
}
