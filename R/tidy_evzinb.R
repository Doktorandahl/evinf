#' EVZINB tidy function
#'
#' @param x An evzinb object
#' @param component Which component should be shown? One of \code{"count"},
#'   \code{"zi"}, \code{"evi"}, \code{"pareto"} or \code{"all"} (the default),
#'   and \code{"scale"} (the EV-state scale, \eqn{\log(\kappa / C_{EV})}) for
#'   an \code{evinf_family(ev = "gpd")} fit.
#' @param coef_type Type of coefficients. Original are the coefficient estimates from the non-bootstrapped version of the model. 'bootstrap_mean' are the mean coefficients across bootstraps, and 'bootstrap_median' are the median coefficients across bootstraps
#' @param standard_error Should bootstrapped standard errors be computed?
#' @param p_value What type of p_values should be computed? 'bootstrapped' are bootstrapped p_values through confidence interval inversion. 'approx' are p-values based on the t-value produced by dividing the coefficient with the standard error.
#' @param confint What type of confidence interval should be computed: \code{"none"},
#'   \code{"bootstrapped"} (percentile interval from the bootstrap distribution) or
#'   \code{"approx"} (\code{estimate +/- qt() * std.error}).
#' @param conf_level Confidence level for the confidence interval
#' @param ci_type The bootstrap interval for \code{confint = "bootstrapped"}: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}} for what each assumes. Bootstrapped p-values are unaffected. In the package's simulations (rounds 13j to 15b), percentile intervals undercovered the Pareto-shape and GPD-scale intercepts (about 0.83--0.89, against 90\% intervals in 13j and 95\% in 14--15b; for a gpd fit at \eqn{n = 2000}, about 96 extreme-value-state observations, 0.835 and 0.87), and \code{"normal"} came closer to nominal there (0.955 and 0.965); see \code{\link{evinf_family}}, section "When to use \code{ev = "gpd"}".
#' @param approx_t_value Should approximate t-values be returned
#' @param symmetric_bootstrap_p Should bootstrap p-values be computed as symmetric (leaving alpha/2 percent in each tail)? FALSE gives non-symmetric, but narrower, intervals. TRUE corresponds most closely to conventional p-values.
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate (default TRUE); see the alpha_floor argument of evinf_control().
#' @param ... Other arguments passed to the tidy function
#'
#' @details When \code{x} was fitted with \code{bootstrap = FALSE}, standard
#'   errors, p-values, t-values and confidence intervals are unavailable; the
#'   estimate column is returned on its own and a message is emitted. Requesting
#'   bootstrapped coefficients for such a model is an error.
#'
#'   A bootstrapped \code{p.value} is never reported below \code{1 / B}, where
#'   \code{B} is the number of usable bootstrap replicates: with no draw
#'   crossing the estimate, the true p-value could be anywhere in
#'   \code{[0, 1/B)}, so it is floored at \code{1/B} rather than reported as
#'   exactly \code{0}.
#'
#'   With \code{component = "all"} the output has one row per coefficient
#'   \emph{per component} (a \code{y.level} column names the component). Like
#'   \code{nnet::multinom()}, this multi-component shape cannot be rendered by
#'   \code{modelsummary::modelsummary()} with its default arguments; pass
#'   \code{shape = term + y.level ~ model} so each component becomes its own
#'   block of rows.
#'
#' @return A tibble with one row per coefficient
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
#' tidy(model)
#'
#' # multi-component table with modelsummary
#' if (requireNamespace("modelsummary", quietly = TRUE) &&
#'     requireNamespace("broom", quietly = TRUE)) {
#'   modelsummary::modelsummary(
#'     model,
#'     shape = term + y.level ~ model,
#'     gof_map = gof_map_evinf()
#'   )
#' }
#' }
#'
#' \donttest{
#' data(hks)
#' # The default C_EV search (c_search = "profile") takes about 30 s on hks
#' # without a parallel plan (see ?evinf_control); the ascent keeps this fast.
#' # c.lim narrows its candidates to a range around the profile maximum
#' # (C_EV = 98), where the ascent finds it.
#' hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log,
#'                   data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
#'                   control = evinf_control(c_search = "ascent",
#'                                         c.lim = c(60, 150), max.diff.par = 0.01))
#' tidy(hks_mod)
#' }
tidy.evzinb <- function(x,
                        component = c('all', 'count', 'zero', 'evi', 'pareto'),
                        coef_type = c('original', 'bootstrap_mean', 'bootstrap_median'),
                        standard_error = TRUE,
                        p_value = c('bootstrapped', 'approx', 'none'),
                        confint = c('none', 'bootstrapped', 'approx'),
                        conf_level = 0.95,
                        ci_type = c('percentile', 'basic', 'normal', 'bc'),
                        approx_t_value = TRUE,
                        symmetric_bootstrap_p = TRUE,
                        exclude_degenerate = TRUE,
                        ...) {
  coef_type <- match.arg(coef_type, c('original', 'bootstrap_mean', 'bootstrap_median'))
  p_value <- match.arg(p_value, c('bootstrapped', 'approx', 'none'))
  confint <- match.arg(confint, c('none', 'bootstrapped', 'approx'))
  ci_type <- match.arg(ci_type)
  # round15 F4: "scale" for an ev = "gpd" fit, after the Pareto block.
  component <- normalize_component(component, evinf_component_choices(x, c('all', 'count', 'zero', 'evi', 'pareto')))

  evinf_tidy_engine(
    x,
    component = component,
    y_levels = evinf_component_choices(x, c('zero', 'evi', 'count', 'pareto')),
    coef_type = coef_type, standard_error = standard_error, p_value = p_value,
    confint = confint, conf_level = conf_level, approx_t_value = approx_t_value,
    symmetric_bootstrap_p = symmetric_bootstrap_p,
    exclude_degenerate = exclude_degenerate, ci_type = ci_type
  )
}

#' EVINB tidy function
#'
#' @param x An evinb object
#' @param component Which component should be shown? One of \code{"count"},
#'   \code{"evi"}, \code{"pareto"} or \code{"all"} (the default).
#' @param coef_type Type of coefficients. Original are the coefficient estimates from the non-bootstrapped version of the model. 'bootstrap_mean' are the mean coefficients across bootstraps, and 'bootstrap_median' are the median coefficients across bootstraps
#' @param standard_error Should bootstrapped standard errors be computed?
#' @param p_value What type of p_values should be computed? 'bootstrapped' are bootstrapped p_values through confidence interval inversion. 'approx' are p-values based on the t-value produced by dividing the coefficient with the standard error.
#' @param confint What type of confidence interval should be computed: \code{"none"},
#'   \code{"bootstrapped"} (percentile interval from the bootstrap distribution) or
#'   \code{"approx"} (\code{estimate +/- qt() * std.error}).
#' @param conf_level Confidence level for the confidence interval
#' @param ci_type The bootstrap interval for \code{confint = "bootstrapped"}: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}} for what each assumes. Bootstrapped p-values are unaffected. In the package's simulations (rounds 13j to 15b), percentile intervals undercovered the Pareto-shape and GPD-scale intercepts (about 0.83--0.89, against 90\% intervals in 13j and 95\% in 14--15b; for a gpd fit at \eqn{n = 2000}, about 96 extreme-value-state observations, 0.835 and 0.87), and \code{"normal"} came closer to nominal there (0.955 and 0.965); see \code{\link{evinf_family}}, section "When to use \code{ev = "gpd"}".
#' @param approx_t_value Should approximate t-values be returned
#' @param symmetric_bootstrap_p Should bootstrap p-values be computed as symmetric (leaving alpha/2 percent in each tail)? FALSE gives non-symmetric, but narrower, intervals. TRUE corresponds most closely to conventional p-values.
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate (default TRUE); see the alpha_floor argument of evinf_control().
#' @param ... Other arguments passed to the tidy function
#'
#' @inherit tidy.evzinb details
#'
#' @return A tibble with one row per coefficient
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
#' tidy(model)
#' }
tidy.evinb <- function(x,
                       component = c('all', 'count', 'evi', 'pareto'),
                       coef_type = c('original', 'bootstrap_mean', 'bootstrap_median'),
                       standard_error = TRUE,
                       p_value = c('bootstrapped', 'approx', 'none'),
                       confint = c('none', 'bootstrapped', 'approx'),
                       conf_level = 0.95,
                       ci_type = c('percentile', 'basic', 'normal', 'bc'),
                       approx_t_value = TRUE,
                       symmetric_bootstrap_p = TRUE,
                       exclude_degenerate = TRUE,
                       ...) {
  coef_type <- match.arg(coef_type, c('original', 'bootstrap_mean', 'bootstrap_median'))
  p_value <- match.arg(p_value, c('bootstrapped', 'approx', 'none'))
  confint <- match.arg(confint, c('none', 'bootstrapped', 'approx'))
  ci_type <- match.arg(ci_type)
  # round15 F4: "scale" for an ev = "gpd" fit, after the Pareto block.
  component <- normalize_component(component, evinf_component_choices(x, c('all', 'count', 'evi', 'pareto')))

  evinf_tidy_engine(
    x,
    component = component,
    y_levels = evinf_component_choices(x, c('evi', 'count', 'pareto')),
    coef_type = coef_type, standard_error = standard_error, p_value = p_value,
    confint = confint, conf_level = conf_level, approx_t_value = approx_t_value,
    symmetric_bootstrap_p = symmetric_bootstrap_p,
    exclude_degenerate = exclude_degenerate, ci_type = ci_type
  )
}


# Shared engine for tidy.evzinb() / tidy.evinb().
evinf_tidy_engine <- function(x, component, y_levels, coef_type, standard_error,
                              p_value, confint, conf_level, approx_t_value,
                              symmetric_bootstrap_p, exclude_degenerate = TRUE,
                              ci_type = "percentile") {

  has_zi <- 'zero' %in% y_levels
  has_boot <- !is.null(x$bootstraps)

  if (!has_boot) {
    if (coef_type != 'original') {
      stop("coef_type = '", coef_type, "' requires a model fitted with bootstrap = TRUE.", call. = FALSE)
    }
    if (standard_error || approx_t_value || p_value != 'none' || confint != 'none') {
      message('tidy(): standard errors, p-values, t-values and confidence intervals ',
              'are unavailable for a model fitted with bootstrap = FALSE; ',
              'returning estimates only.')
    }
    standard_error <- FALSE
    approx_t_value <- FALSE
    p_value <- 'none'
    confint <- 'none'
  }
  if (has_boot && (p_value == 'approx' || confint == 'approx')) {
    standard_error <- TRUE
  }
  if (!standard_error) {
    # audit0.10 §1.2: `statistic` needs `std.error`, which is only computed
    # when standard_error is TRUE.
    approx_t_value <- FALSE
  }

  nobs <- evinf_nobs(x)  # round9 D.2: sum(weights), row count when unweighted
  npar <- length(x$par.all)
  err_df <- nobs - npar

  boot_tabs <- list()
  if (has_boot) {
    x$bootstraps <- evinf_usable_bootstraps(x, exclude_degenerate)
    boot_long <- function(slot) {
      x$bootstraps %>%
        purrr::map('coef') %>%
        purrr::map(slot) %>%
        dplyr::bind_rows() %>%
        tidyr::pivot_longer(dplyr::everything(), names_to = 'term')
    }
    boot_tabs$count <- boot_long('Beta.NB')
    boot_tabs$evi <- boot_long('Beta.multinom.PL')
    boot_tabs$pareto <- boot_long('Beta.PL')
    if (has_zi) {
      boot_tabs$zero <- boot_long('Beta.multinom.ZC')
    }
    if ('scale' %in% y_levels) {
      boot_tabs$scale <- boot_long('Beta.Scale')  # round15 F4
    }
  }

  specs <- list(
    count = list(names = names(x$coef$Beta.NB), est = x$coef$Beta.NB),
    evi = list(names = names(x$coef$Beta.multinom.PL), est = x$coef$Beta.multinom.PL),
    pareto = list(names = names(x$coef$Beta.PL), est = x$coef$Beta.PL)
  )
  if (has_zi) {
    specs$zero <- list(names = names(x$coef$Beta.multinom.ZC), est = x$coef$Beta.multinom.ZC)
  }
  if ('scale' %in% y_levels) {
    specs$scale <- list(names = names(x$coef$Beta.Scale), est = x$coef$Beta.Scale)
  }

  build_component <- function(cn) {
    spec <- specs[[cn]]
    boot <- boot_tabs[[cn]]
    tab <- switch(coef_type,
      original = dplyr::tibble(term = spec$names, estimate = as.numeric(spec$est)),
      bootstrap_mean = dplyr::tibble(term = spec$names) %>%
        dplyr::left_join(boot %>% dplyr::group_by(.data$term) %>%
                           dplyr::summarize(estimate = mean(.data$value)), by = 'term'),
      bootstrap_median = dplyr::tibble(term = spec$names) %>%
        dplyr::left_join(boot %>% dplyr::group_by(.data$term) %>%
                           dplyr::summarize(estimate = median(.data$value)), by = 'term'))

    if (standard_error) {
      tab <- tab %>% dplyr::left_join(
        boot %>% dplyr::group_by(.data$term) %>% dplyr::summarize(std.error = sd(.data$value)),
        by = 'term')
    }
    if (approx_t_value) {
      tab <- tab %>% dplyr::mutate(statistic = .data$estimate / .data$std.error)
    }
    if (p_value == 'bootstrapped') {
      tab <- tab %>% dplyr::left_join(
        dplyr::left_join(boot, tab, by = 'term') %>%
          dplyr::group_by(.data$term) %>%
          dplyr::summarize(p.value = bootstrap_p_value_calculator(
            .data$value, .data$estimate[1], symmetric = symmetric_bootstrap_p)),
        by = 'term')
    } else if (p_value == 'approx') {
      tab <- tab %>% dplyr::mutate(
        p.value = 2 * pt(abs(.data$estimate / .data$std.error), df = err_df, lower.tail = FALSE))
    }
    # round13i B1: the interval of `ci_type`, about the full-sample estimate.
    evinf_boot_confint(tab, boot, confint, conf_level, err_df, ci_type,
                       est = stats::setNames(as.numeric(spec$est), spec$names))
  }

  # round15 F4: a gpd fit's usable replicates at the scale's floor and
  # ceiling, as attributes (NULL for a Pareto fit or without bootstraps).
  add_bounds <- function(out) {
    if ('scale' %in% y_levels && has_boot) {
      attr(out, 'replicates_at_kappa_floor') <- evinf_boot_kappa_share(x$bootstraps, 'floor')
      attr(out, 'replicates_at_kappa_ceiling') <- evinf_boot_kappa_share(x$bootstraps, 'ceiling')
      # round15b B1 (D20): bootstrapped intervals truncated at a bound.
      if (identical(confint, 'bootstrapped')) {
        evinf_bound_message(x, exclude_degenerate)
      }
    }
    out
  }

  if (component != 'all') {
    return(add_bounds(build_component(component)))
  }

  # `y.level` follows the broom multinomial convention. As with nnet::multinom,
  # modelsummary() needs `shape = term + y.level ~ model` (or a vcov= argument)
  # to lay out the components; there is no way to make bare modelsummary(model)
  # work while keeping one row per (component, term).
  out <- dplyr::bind_rows(lapply(y_levels, function(cn) {
    dplyr::mutate(build_component(cn), y.level = cn, .before = 1)
  })) %>%
    dplyr::mutate(y.level = factor(.data$y.level, levels = y_levels))
  add_bounds(out)
}

# round15b B1 (D20): when more than `threshold` (10%) of a gpd fit's usable
# bootstrap replicates sit at a scale bound, the bound truncates the
# bootstrap distribution of the scale and shape coefficients, and their
# intervals with it. Returns the note naming the bound(s) and the share, or
# NULL (a Pareto fit, no bootstraps, no usable replicate, or every share at
# or below the threshold). The shares are evinf_boot_kappa_share()'s, over
# the usable replicates (exclude_degenerate as for the intervals).
evinf_bound_note <- function(object, exclude_degenerate = TRUE, threshold = 0.10) {
  if (!evinf_is_gpd(object) || is.null(object$bootstraps)) {
    return(NULL)
  }
  ub <- evinf_usable_bootstraps(object, exclude_degenerate)
  if (!length(ub)) {
    return(NULL)
  }
  sh <- c(kappa_floor = evinf_boot_kappa_share(ub, 'floor'),
          kappa_ceiling = evinf_boot_kappa_share(ub, 'ceiling'))
  sh <- sh[is.finite(sh) & sh > threshold]
  if (!length(sh)) {
    return(NULL)
  }
  paste0(
    'Note: ', paste0(sprintf('%.0f%%', 100 * sh), ' of the ', length(ub),
                     ' usable bootstrap replicates sit at ', names(sh), collapse = ', and '),
    ' (the bound on the GPD scale, kappa / C_EV, of the exceedances). ',
    'Bootstrap intervals for the scale and shape (pareto) coefficients are ',
    'truncated there and should be read with caution.'
  )
}

# round15b B1: message() the note of evinf_bound_note(), if any.
evinf_bound_message <- function(object, exclude_degenerate = TRUE) {
  note <- evinf_bound_note(object, exclude_degenerate)
  if (!is.null(note)) {
    message(note)
  }
  invisible(note)
}

# round15 F4: the share of (usable) bootstrap replicates whose scale ended at
# its floor or ceiling.
evinf_boot_kappa_share <- function(boots, which = c('floor', 'ceiling')) {
  which <- match.arg(which)
  field <- if (which == 'floor') 'kappa_at_floor' else 'kappa_at_ceiling'
  boots <- Filter(function(b) !inherits(b, 'try-error'), boots)
  if (!length(boots)) {
    return(NA_real_)
  }
  mean(vapply(boots, function(b) isTRUE(b[[field]]), logical(1)))
}
