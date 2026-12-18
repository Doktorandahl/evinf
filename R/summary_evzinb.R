#' EVZINB summary function
#'
#' @param object an EVZINB object
#' @param coef Type of coefficients. Original are the coefficient estimates from the non-bootstrapped version of the model. 'bootstrapped_mean' are the mean coefficients across bootstraps, and 'bootstrapped_median' are the median coefficients across bootstraps
#' @param standard_error Should standard errors be computed?
#' @param p_value What type of p_values should be computed? 'bootstrapped' are bootstrapped p_values through confidence interval inversion. 'approx' are p-values based on the t-value produced by dividing the coefficient with the standard error. 'both' returns both.
#' @param bootstrapped_props Type of bootstrapped proportions of component proportions to be returned
#' @param approx_t_value Should approximate t-values be returned
#' @param symmetric_bootstrap_p Should bootstrap p-values be computed as symmetric (leaving alpha/2 percent in each tail)? FALSE gives non-symmetric, but narrower, intervals. TRUE corresponds most closely to conventional p-values.
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate (default TRUE); see the alpha_floor argument of evinf_control().
#' @param ... Additional arguments passed to the summary function
#'
#' @details When \code{object} was fitted with \code{bootstrap = FALSE}, the
#'   bootstrap-based quantities (standard errors, p-values, approximate t-values
#'   and bootstrapped proportions) are unavailable; the summary then reports the
#'   point estimates only, \code{n_failed_bootstraps} is \code{NA}, and a message
#'   is emitted. Requesting bootstrapped coefficients for such a model is an error.
#'
#'   A bootstrapped p-value is never reported below \code{1 / B}, where
#'   \code{B} is the number of usable bootstrap replicates: with no draw
#'   crossing the estimate, the true p-value could be anywhere in
#'   \code{[0, 1/B)}, so it is floored at \code{1/B} rather than reported as
#'   exactly \code{0}. \code{print.summary.evzinb()} / \code{print.summary.evinb()}
#'   show this as \code{"< 1/B"} (e.g. \code{"<0.01"} for 100 usable
#'   bootstraps) rather than the default, misleadingly precise \code{"<2e-16"}.
#'
#' @return An EVZINB summary object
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
#' summary(model)
#' }
summary.evzinb <- function(object, coef = c('original', 'bootstrapped_mean', 'bootstrapped_median'),
                           standard_error = TRUE, p_value = c('bootstrapped', 'approx', 'both', 'none'),
                           bootstrapped_props = c('none', 'mean', 'median'), approx_t_value = TRUE,
                           symmetric_bootstrap_p = TRUE, exclude_degenerate = TRUE, ...) {

  coef <- match.arg(coef, c('original', 'bootstrapped_mean', 'bootstrapped_median'))
  p_value <- match.arg(p_value, c('bootstrapped', 'approx', 'both', 'none'))
  bootstrapped_props <- match.arg(bootstrapped_props, c('none', 'mean', 'median'))

  parts <- evinf_summary_components(
    object,
    # round15 F4: the scale block (ev = "gpd") follows the Pareto block.
    components = evinf_component_choices(object, c('count', 'zero', 'evi', 'pareto')),
    coef = coef, standard_error = standard_error, p_value = p_value,
    bootstrapped_props = bootstrapped_props, approx_t_value = approx_t_value,
    symmetric_bootstrap_p = symmetric_bootstrap_p, exclude_degenerate = exclude_degenerate
  )

  res <- list(coefficients = parts$coefficients,
              model_statistics = parts$model_statistics,
              component_proportions = parts$component_proportions,
              family = parts$family,
              n_failed_bootstraps = parts$n_failed_bootstraps,
              n_degenerate_bootstraps = parts$n_degenerate_bootstraps,
              n_bootstraps_used = parts$n_bootstraps_used)
  res <- evinf_summary_gpd(res, object, exclude_degenerate)
  class(res) <- 'summary.evzinb'
  res
}

#' EVINB summary function
#'
#' @param object an EVINB object
#' @param coef Type of coefficients. Original are the coefficient estimates from the non-bootstrapped version of the model. 'bootstrapped_mean' are the mean coefficients across bootstraps, and 'bootstrapped_median' are the median coefficients across bootstraps
#' @param standard_error Should standard errors be computed?
#' @param p_value What type of p_values should be computed? 'bootstrapped' are bootstrapped p_values through confidence interval inversion. 'approx' are p-values based on the t-value produced by dividing the coefficient with the standard error. 'both' returns both.
#' @param bootstrapped_props Type of bootstrapped proportions of component proportions to be returned
#' @param approx_t_value Should approximate t-values be returned
#' @param symmetric_bootstrap_p Should bootstrap p-values be computed as symmetric (leaving alpha/2 percent in each tail)? FALSE gives non-symmetric, but narrower, intervals. TRUE corresponds most closely to conventional p-values.
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate (default TRUE); see the alpha_floor argument of evinf_control().
#' @param ... Additional arguments passed to the summary function
#'
#' @inherit summary.evzinb details
#'
#' @return An EVINB summary object
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here. The ascent, and the tolerance
#' # before round 13j (max.diff.par = 0.01; the default is 1e-3, see
#' # ?evinf_control), keep this example fast.
#' model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5,
#'                boot_seed = 1, control = evinf_control(c_search = "ascent",
#'                                                       max.diff.par = 0.01))
#' summary(model)
#' }
summary.evinb <- function(object, coef = c('original', 'bootstrapped_mean', 'bootstrapped_median'),
                          standard_error = TRUE, p_value = c('bootstrapped', 'approx', 'both', 'none'),
                          bootstrapped_props = c('none', 'mean', 'median'), approx_t_value = TRUE,
                          symmetric_bootstrap_p = TRUE, exclude_degenerate = TRUE, ...) {

  coef <- match.arg(coef, c('original', 'bootstrapped_mean', 'bootstrapped_median'))
  p_value <- match.arg(p_value, c('bootstrapped', 'approx', 'both', 'none'))
  bootstrapped_props <- match.arg(bootstrapped_props, c('none', 'mean', 'median'))

  parts <- evinf_summary_components(
    object,
    # round15 F4: the scale block (ev = "gpd") follows the Pareto block.
    components = evinf_component_choices(object, c('count', 'evi', 'pareto')),
    coef = coef, standard_error = standard_error, p_value = p_value,
    bootstrapped_props = bootstrapped_props, approx_t_value = approx_t_value,
    symmetric_bootstrap_p = symmetric_bootstrap_p, exclude_degenerate = exclude_degenerate
  )

  res <- list(coefficients = parts$coefficients,
              model_statistics = parts$model_statistics,
              component_proportions = parts$component_proportions,
              family = parts$family,
              n_failed_bootstraps = parts$n_failed_bootstraps,
              n_degenerate_bootstraps = parts$n_degenerate_bootstraps,
              n_bootstraps_used = parts$n_bootstraps_used)
  res <- evinf_summary_gpd(res, object, exclude_degenerate)
  class(res) <- 'summary.evinb'
  res
}


# Shared engine for summary.evzinb() / summary.evinb().
evinf_summary_components <- function(object, components, coef, standard_error, p_value,
                                     bootstrapped_props, approx_t_value, symmetric_bootstrap_p,
                                     exclude_degenerate = TRUE) {

  has_zi <- 'zero' %in% components
  has_boot <- !is.null(object$bootstraps)
  n_failed_bootstraps <- NA_integer_
  n_degenerate_bootstraps <- NA_integer_
  n_bootstraps_used <- NA_integer_

  if (!has_boot) {
    if (coef != 'original') {
      stop("coef = '", coef, "' requires a model fitted with bootstrap = TRUE.", call. = FALSE)
    }
    if (standard_error || approx_t_value || p_value != 'none' || bootstrapped_props != 'none') {
      message('summary(): bootstrap-based quantities (standard errors, p-values, ',
              't-values, bootstrapped proportions) are unavailable for a model ',
              'fitted with bootstrap = FALSE; returning estimates only.')
    }
    standard_error <- FALSE
    approx_t_value <- FALSE
    p_value <- 'none'
    bootstrapped_props <- 'none'
  }
  if (has_boot && p_value %in% c('approx', 'both')) {
    standard_error <- TRUE
  }
  if (!standard_error) {
    # audit0.10 §1.2: approx_t needs `se`, which is only computed when
    # standard_error is TRUE.
    approx_t_value <- FALSE
  }

  nobs <- evinf_nobs(object)  # round9 D.2: sum(weights), row count when unweighted
  npar <- length(object$par.all)

  prop_names <- if (has_zi) c('zero', 'count', 'evi') else c('count', 'evi')
  props <- object$props %>%
    dplyr::as_tibble(.name_repair = ~prop_names) %>%
    tidyr::pivot_longer(dplyr::everything(), names_to = 'state') %>%
    dplyr::group_by(.data$state) %>%
    dplyr::summarize(mean_prop = mean(.data$value))
  if (has_zi) {
    props <- props %>% dplyr::slice(c(3, 1, 2))
  }

  # round9 E.1: a Poisson count state has no Alpha.NB at all -- report it as
  # absent (NA), not as a bootstrap-aggregation error over a list of NULLs.
  is_poisson <- isTRUE((object$family %||% evinf_family())$count == "poisson")
  alpha_nb <- if (is_poisson) c(Alpha_NB = NA_real_) else
    c(Alpha_NB = as.numeric(object$coef$Alpha.NB))
  C_est <- c(C = as.numeric(object$coef$C))

  boot_tabs <- list()
  if (has_boot) {
    bc <- evinf_boot_counts(object)
    n_failed_bootstraps <- bc$n_failed_bootstraps
    n_degenerate_bootstraps <- bc$n_degenerate_bootstraps
    n_bootstraps_used <- bc$n_bootstraps
    object$bootstraps <- evinf_usable_bootstraps(object, exclude_degenerate)

    boot_long <- function(slot) {
      object$bootstraps %>%
        purrr::map('coef') %>%
        purrr::map(slot) %>%
        dplyr::bind_rows() %>%
        tidyr::pivot_longer(dplyr::everything(), names_to = 'Variable')
    }
    boot_tabs$count <- boot_long('Beta.NB')
    boot_tabs$evi <- boot_long('Beta.multinom.PL')
    boot_tabs$pareto <- boot_long('Beta.PL')
    if (has_zi) {
      boot_tabs$zero <- boot_long('Beta.multinom.ZC')
    }
    if ('scale' %in% components) {
      boot_tabs$scale <- boot_long('Beta.Scale')  # round15 F4
    }

    # round11 (found via R CMD check --run-donttest on ?evzinb's hks example):
    # purrr::reduce(rbind) short-circuits on a length-1 list and returns the
    # single colMeans() vector unchanged, instead of a 1-row matrix -- which
    # happens whenever exactly one bootstrap replicate survives
    # evinf_usable_bootstraps() (e.g. a small n_bootstraps with one erroring
    # or degenerate replicate). as_tibble() then reads that bare 3-element
    # vector as 3 rows of 1 column, and .name_repair = ~prop_names (length 3)
    # errors ("Repaired names have length 3 instead of length 1"). do.call()
    # always calls rbind(), even on a length-1 list, so this always produces
    # a proper n_usable x 3 matrix.
    props_boot_mat <- do.call(rbind, purrr::map(
      purrr::map(object$bootstraps, 'props'), colMeans
    ))
    props_boot <- props_boot_mat %>%
      dplyr::as_tibble(.name_repair = ~prop_names) %>%
      tidyr::pivot_longer(dplyr::everything(), names_to = 'state') %>%
      dplyr::group_by(.data$state) %>%
      dplyr::summarize(bootstrap_mean = mean(.data$value),
                       bootstrap_median = median(.data$value),
                       standard_error = sd(.data$value))
    props_boot <- switch(bootstrapped_props,
      median = dplyr::select(props_boot, "state", "bootstrap_median", "standard_error"),
      mean = dplyr::select(props_boot, "state", "bootstrap_mean", "standard_error"),
      dplyr::select(props_boot, "state", "standard_error"))
    props <- dplyr::left_join(props, props_boot, by = 'state')

    if (!is_poisson) {
      alpha_nb_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Alpha.NB') %>% purrr::reduce(c)
      alpha_nb <- c(alpha_nb, bootstrap_mean = mean(alpha_nb_boot),
                    bootstrap_median = median(alpha_nb_boot), standard_error = sd(alpha_nb_boot))
    }
    C_est_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('C') %>% purrr::reduce(c)
    C_est <- c(C_est, bootstrap_mean = mean(C_est_boot),
               bootstrap_median = median(C_est_boot), standard_error = sd(C_est_boot))
  }

  build_component <- function(orig) {
    boot <- boot_tabs[[orig$slot]]
    tab <- switch(coef,
      original = dplyr::tibble(Variable = orig$names, Estimate = orig$est),
      bootstrapped_mean = dplyr::tibble(Variable = orig$names) %>%
        dplyr::left_join(boot %>% dplyr::group_by(.data$Variable) %>%
                           dplyr::summarize(Estimate = mean(.data$value)), by = 'Variable'),
      bootstrapped_median = dplyr::tibble(Variable = orig$names) %>%
        dplyr::left_join(boot %>% dplyr::group_by(.data$Variable) %>%
                           dplyr::summarize(Estimate = median(.data$value)), by = 'Variable'))
    if (standard_error) {
      tab <- tab %>% dplyr::left_join(
        boot %>% dplyr::group_by(.data$Variable) %>% dplyr::summarize(se = sd(.data$value)),
        by = 'Variable')
    }
    if (approx_t_value) {
      tab <- tab %>% dplyr::mutate(approx_t = .data$Estimate / .data$se)
    }
    if (p_value %in% c('bootstrapped', 'both')) {
      tab <- tab %>% dplyr::left_join(
        dplyr::left_join(boot, tab, by = 'Variable') %>%
          dplyr::group_by(.data$Variable) %>%
          dplyr::summarize(bootstrap_p = bootstrap_p_value_calculator(
            .data$value, .data$Estimate[1], symmetric = symmetric_bootstrap_p)),
        by = 'Variable')
    }
    if (p_value %in% c('approx', 'both')) {
      tab <- tab %>% dplyr::mutate(
        approx_p = 2 * pt(abs(.data$Estimate / .data$se), df = nobs - npar, lower.tail = FALSE))
    }
    tab
  }

  specs <- list(
    count = list(slot = 'count',
                 names = names(object$coef$Beta.NB), est = object$coef$Beta.NB),
    evi = list(slot = 'evi',
               names = names(object$coef$Beta.multinom.PL), est = object$coef$Beta.multinom.PL),
    pareto = list(slot = 'pareto',
                  names = names(object$coef$Beta.PL), est = object$coef$Beta.PL)
  )
  if (has_zi) {
    specs$zero <- list(slot = 'zero',
                       names = names(object$coef$Beta.multinom.ZC), est = object$coef$Beta.multinom.ZC)
  }
  if ('scale' %in% components) {
    specs$scale <- list(slot = 'scale',
                        names = names(object$coef$Beta.Scale), est = object$coef$Beta.Scale)
  }

  coefficients <- stats::setNames(lapply(components, function(cn) build_component(specs[[cn]])), components)

  n_above_c <- sum(object$data$y >= object$coef$C)

  list(
    coefficients = coefficients,
    model_statistics = list(Alpha_nb = alpha_nb, C = C_est,
                            Obs = c(Obs = nobs, pars = npar, df = nobs - npar),
                            fit = c(logLik = object$log.lik, AIC = object$AIC, BIC = object$BIC),
                            converged = isTRUE(object$converge),
                            n_above_c = n_above_c,
                            loglik_recomputed = isTRUE(object$loglik_recomputed)),
    component_proportions = props,
    family = object$family %||% evinf_family(),
    n_failed_bootstraps = n_failed_bootstraps,
    n_degenerate_bootstraps = n_degenerate_bootstraps,
    n_bootstraps_used = n_bootstraps_used
  )
}


error_remover <- function(object){
  if('try-error' %in% class(object)){
    return(NULL)
  }else{
    return(object)
  }
}

bootstrap_p_value_calculator <- function(x,estimate = NULL, estimate_fallback = c('median','mean'), symmetric = TRUE){
  if(is.null(estimate)){
    estimate_fallback <- match.arg(estimate_fallback,c('median','mean'))
    estimate <- do.call(estimate_fallback,list(x=x))
  }
  p <- if(symmetric){
   if(estimate>=0){
     min(1,2*mean(x<0))
   }else{
     min(1,2*mean(x>=0))
   }
  }else{
    mean(abs(x-estimate)>=abs(estimate))
  }
  # audit0.10 §1.11: the smallest p resolvable from B draws is ~1/B (no draw
  # crossed the estimate); floor there instead of reporting exactly 0, which
  # printCoefmat() would otherwise show as the misleadingly precise "<2e-16".
  max(p, 1 / length(x))
}


# --- the gpd blocks (round15 F4, F4b) --------------------------------------

# For an ev = "gpd" fit: the derived EV-state parameters (F4b) and the
# scale's floor/ceiling bookkeeping, added to a summary list. A Pareto fit's
# summary is returned unchanged.
evinf_summary_gpd <- function(res, object, exclude_degenerate = TRUE) {
  if (!evinf_is_gpd(object)) {
    return(res)
  }
  boots <- if (is.null(object$bootstraps)) list() else
    evinf_usable_bootstraps(object, exclude_degenerate)
  res$ev_derived <- evinf_ev_derived(object, boots)
  res$kappa_bounds <- list(
    floor = isTRUE(object$kappa_at_floor),
    ceiling = isTRUE(object$kappa_at_ceiling),
    kappa_floor = object$control$kappa_floor %||% 0.1,
    kappa_ceiling = object$control$kappa_ceiling %||% 1e3,
    boot_floor = if (length(boots)) evinf_boot_kappa_share(boots, 'floor') else NA_real_,
    boot_ceiling = if (length(boots)) evinf_boot_kappa_share(boots, 'ceiling') else NA_real_
  )
  # round15b B1 (D20): printed by print.summary.*.
  res$bound_note <- evinf_bound_note(object, exclude_degenerate)
  res
}

# F4b: the distribution over the observations (min / median / max) of alpha,
# kappa, kappa / C_EV, xi and sigma -- through evinf_ev_params(), the code
# behind predict(type = "ev_params") -- with a 95% percentile bootstrap
# interval for each median where bootstraps exist; and kappa / C_EV at the
# median covariates (the pure Pareto is kappa / C_EV = 1).
evinf_ev_derived <- function(object, boots = list(), level = 0.95) {
  nd <- object$data$data
  ep <- evinf_ev_params(object)
  tab <- tibble::tibble(
    quantity = colnames(ep),
    min = apply(ep, 2, min),
    median = apply(ep, 2, stats::median),
    max = apply(ep, 2, max)
  )
  # kappa / C_EV at the median of each scale-design column.
  at_median <- function(coefs) {
    z <- c(1, apply(object$data$x.sc, 2, stats::median))
    off <- stats::median(object$offset_sc %||% 0)
    exp(sum(z * coefs$Beta.Scale) + off)
  }
  ratio_med <- at_median(object$coef)
  qs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  ratio_ci <- c(NA_real_, NA_real_)
  if (length(boots)) {
    med_b <- do.call(rbind, lapply(boots, function(b)
      apply(evinf_ev_params(b, newdata = nd), 2, stats::median)))
    tab$median_lo <- apply(med_b, 2, stats::quantile, probs = qs[1], names = FALSE)
    tab$median_hi <- apply(med_b, 2, stats::quantile, probs = qs[2], names = FALSE)
    ratio_ci <- stats::quantile(vapply(boots, function(b) at_median(b$coef), numeric(1)),
                                qs, names = FALSE)
  }
  list(table = tab, ratio_at_median = ratio_med, ratio_at_median_ci = ratio_ci,
       level = level)
}
