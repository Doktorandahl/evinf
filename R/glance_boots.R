#' zinbboot and nbboot glance functions
#'
#' @param x An nbboot or zinbboot object
#' @param ... Further arguments to be passed to glance()
#'
#' @return A one-row tibble of goodness-of-fit statistics, including whether the
#'   full-sample model converged and the number of (failed) bootstraps.
#' @seealso \code{\link[generics]{glance}}
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here. The ascent, and the tolerance
#' # before round 13j (max.diff.par = 0.01; the default is 1e-3, see
#' # ?evinf_control), keep this example fast.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
#'                 boot_seed = 1, control = evinf_control(c_search = "ascent",
#'                                                        max.diff.par = 0.01))
#' # init_theta starts glm.nb() near its estimate (about 0.29) rather than
#' # from a Poisson fit, which need not converge on every resample.
#' zinb_comp <- compare_models(model, init_theta = 0.3)
#' glance(zinb_comp$zinb)
#' glance(zinb_comp$nb)
#' }
glance.zinbboot <- function(x, ...) {
  boot <- evinf_boot_counts(x)

  tibble::tibble(
    nobs = x$full_run$n,
    npar = nrow(x$full_run$vcov) + 1,
    alpha = 1 / x$full_run$theta,
    aic = AIC(x$full_run),
    bic = BIC(x$full_run),
    logLik = x$full_run$loglik,
    converged = isTRUE(x$full_run$converged),
    n_bootstraps = boot$n_bootstraps,
    n_failed_bootstraps = boot$n_failed_bootstraps
  )
}

#' @rdname glance.zinbboot
#' @export
glance.nbboot <- function(x, ...) {
  boot <- evinf_boot_counts(x)

  tibble::tibble(
    nobs = nrow(x$full_run$model),
    npar = x$full_run$rank,
    alpha = 1 / x$full_run$theta,
    aic = AIC(x$full_run),
    bic = BIC(x$full_run),
    logLik = as.numeric(logLik(x$full_run)),
    converged = isTRUE(x$full_run$converged),
    n_bootstraps = boot$n_bootstraps,
    n_failed_bootstraps = boot$n_failed_bootstraps
  )
}

#' zipboot and poissonboot glance functions
#'
#' @param x A poissonboot or zipboot object
#' @param ... Further arguments to be passed to glance()
#'
#' @return A one-row tibble of goodness-of-fit statistics, including whether the
#'   full-sample model converged and the number of (failed) bootstraps.
#'   \code{alpha} is \code{NA}: neither baseline has a dispersion parameter
#'   (round9 E.3).
#' @seealso \code{\link[generics]{glance}}
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here. The ascent, and the tolerance
#' # before round 13j (max.diff.par = 0.01; the default is 1e-3, see
#' # ?evinf_control), keep this example fast.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, family = "poisson",
#'                 n_bootstraps = 5, boot_seed = 1,
#'                 control = evinf_control(c_search = "ascent",
#'                                         max.diff.par = 0.01))
#' # Fit only the competitors shown here.
#' zip_comp <- compare_models(model, nb_comparison = FALSE,
#'                            zinb_comparison = FALSE)
#' glance(zip_comp$zip)
#' glance(zip_comp$poisson)
#' }
glance.zipboot <- function(x, ...) {
  boot <- evinf_boot_counts(x)

  tibble::tibble(
    nobs = x$full_run$n,
    npar = nrow(x$full_run$vcov),
    alpha = NA_real_,
    aic = AIC(x$full_run),
    bic = BIC(x$full_run),
    logLik = x$full_run$loglik,
    converged = isTRUE(x$full_run$converged),
    n_bootstraps = boot$n_bootstraps,
    n_failed_bootstraps = boot$n_failed_bootstraps
  )
}

#' @rdname glance.zipboot
#' @export
glance.poissonboot <- function(x, ...) {
  boot <- evinf_boot_counts(x)

  tibble::tibble(
    nobs = nrow(x$full_run$model),
    npar = x$full_run$rank,
    alpha = NA_real_,
    aic = AIC(x$full_run),
    bic = BIC(x$full_run),
    logLik = as.numeric(logLik(x$full_run)),
    converged = isTRUE(x$full_run$converged),
    n_bootstraps = boot$n_bootstraps,
    n_failed_bootstraps = boot$n_failed_bootstraps
  )
}

#' hurdleboot glance function
#'
#' @param x A hurdleboot object
#' @param ... Further arguments to be passed to glance()
#'
#' @return A one-row tibble of goodness-of-fit statistics, including whether the
#'   full-sample model converged and the number of (failed) bootstraps.
#'   \code{alpha} is \code{NA} when the hurdle competitor's count distribution
#'   is Poisson (round12 B1, mirroring \code{alpha}'s \code{NA} for
#'   \code{glance.zipboot()}).
#' @seealso \code{\link[generics]{glance}}
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here. The ascent, and the tolerance
#' # before round 13j (max.diff.par = 0.01; the default is 1e-3, see
#' # ?evinf_control), keep this example fast.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
#'                 family = evinf_family(zero = "hurdle"), n_bootstraps = 5,
#'                 boot_seed = 1, control = evinf_control(c_search = "ascent",
#'                                                        max.diff.par = 0.01))
#' # Fit only the competitor shown here.
#' hurdle_comp <- compare_models(model, nb_comparison = FALSE,
#'                               zinb_comparison = FALSE)
#' glance(hurdle_comp$hurdle)
#' }
glance.hurdleboot <- function(x, ...) {
  boot <- evinf_boot_counts(x)
  is_nb <- identical(x$full_run$dist$count, "negbin")

  tibble::tibble(
    nobs = x$full_run$n,
    npar = nrow(x$full_run$vcov) + (if (is_nb) 1L else 0L),
    alpha = if (is_nb) 1 / x$full_run$theta else NA_real_,
    aic = AIC(x$full_run),
    bic = BIC(x$full_run),
    logLik = x$full_run$loglik,
    converged = isTRUE(x$full_run$converged),
    n_bootstraps = boot$n_bootstraps,
    n_failed_bootstraps = boot$n_failed_bootstraps
  )
}
