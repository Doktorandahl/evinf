# Estimation internals: the log-likelihood profile over the C_EV candidate set.
# See R/em_fit.R for the map of how the em_*.R files fit together.

#' Profile the log-likelihood over the extreme-value threshold
#'
#' Evaluates the full-data log-likelihood at each candidate value of the
#' extreme-value threshold \eqn{C_{EV}}, holding all other parameters fixed, and
#' returns the profile together with its maximiser. This is the ECME update of
#' \eqn{C_{EV}} in Appendix A1 of Randahl and Vegelius (2024); it is run once per
#' EM iteration, in both the warm-up and the convergence phase.
#'
#' @param y Numeric response vector.
#' @param x_obj List of component design matrices (see
#'   \code{\link{em_extend_design}}).
#' @param par List of current parameter values with elements
#'   \code{Beta.multinom.ZC}, \code{Beta.multinom.PL}, \code{Beta.NB},
#'   \code{Alpha.NB}, \code{Beta.PL}.
#' @param c_candidates Numeric vector of candidate \eqn{C_{EV}} values, from
#'   \code{\link{em_c_candidates}}.
#' @param family An \code{\link{evinf_family}()} object (round9 E.1).
#' @param keep_c \code{NULL}, or the value of \code{c_hat} to return when the
#'   log-likelihood is non-finite at every candidate (round13f C1); with
#'   \code{NULL} that is an error.
#'
#' @return A list with
#'   \describe{
#'     \item{profile}{a data frame with columns \code{c} and \code{loglik};}
#'     \item{c_hat}{the candidate(s) attaining the maximum log-likelihood;}
#'     \item{loglik_max}{that maximum;}
#'     \item{nonfinite}{\code{TRUE} only when every candidate's
#'       log-likelihood is non-finite and \code{keep_c} was returned.}
#'   }
#'
#' @seealso \code{\link{evzinb}()}, \code{\link{evinb}()}
#' @keywords internal
em_profile_c <- function(y, x_obj, par, c_candidates, family = evinf_family(),
                         keep_c = NULL) {
  ext <- em_extend_design(x_obj, length(y))

  # round8 A.1 (audit §5.4): one C++ call over the whole candidate grid
  # instead of a vapply() over log_lik_fun() -- see log_lik_profile_fun() for
  # why (it shares the O(n) work below the candidate loop instead of redoing
  # it once per candidate).
  loglik <- as.numeric(log_lik_profile_fun(
    par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB, par$Alpha.NB,
    par$Beta.PL, c_candidates,
    ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
    ext$offset_zc, ext$offset_pl_mult, ext$weights, evinf_family_count_code(family),
    evinf_family_zero_code(family), ext$has_weights,
    # round14 B3 / C2: an ev = "gpd" fit's scale block, held fixed over the
    # candidates (NULL, unread, for ev = "pareto").
    evinf_family_ev_code(family), ext$sc, par$Beta.Scale, ext$offset_sc
  ))

  # audit0.10 §1.4: which(loglik == max(loglik)) returns a vector on an exact
  # tie and integer(0) when every value is NaN (max(loglik) is then NaN too,
  # and nothing equals NaN) -- both break the while() condition in em_fit().
  # which.max() always returns a single index and ignores NaN/-Inf entries.
  if (all(!is.finite(loglik))) {
    # round13f C1: em_fit() keeps its current C_EV instead (`keep_c`) and
    # records that the profile failed.
    if (!is.null(keep_c)) {
      return(list(
        profile = data.frame(c = c_candidates, loglik = loglik),
        c_hat = keep_c,
        loglik_max = NA_real_,
        nonfinite = TRUE
      ))
    }
    stop(
      "The log-likelihood is NaN or infinite for all tested values of c in ",
      "the c-range. Try expanding the c-range with the c.lim argument of the function"
    )
  }

  list(
    profile = data.frame(c = c_candidates, loglik = loglik),
    c_hat = c_candidates[which.max(loglik)],
    loglik_max = max(loglik, na.rm = TRUE)
  )
}
