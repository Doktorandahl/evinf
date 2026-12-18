


#' Bootstrap coefficient extractor
#'
#' @param object a fitted model with bootstraps of class evzinb, evinb, nbboot, or zinbboot
#' @param ... Arguments passed to methods, in particular \code{component}
#'   (not for nbboot): one of \code{"count"}, \code{"zero"}, \code{"evi"},
#'   \code{"pareto"} or \code{"all"}, and \code{"scale"} for an
#'   \code{evinf_family(ev = "gpd")} fit. The pre-0.9.4 names \code{"nb"},
#'   \code{"zi"} and \code{"evinf"} are still accepted with a deprecation
#'   warning.
#'
#' @return A tibble with coefficient values, one row per bootstrap and component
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
#' # The four components of the model, one at a time or all together.
#' coefficient_extractor(model, component = "count")
#' coefficient_extractor(model, component = "zero")
#' coefficient_extractor(model, component = "evi")
#' coefficient_extractor(model, component = "pareto")
#' coefficient_extractor(model, component = "all")
#' # The competitors of compare_models(), from the same fit.
#' # init_theta starts glm.nb() near its estimate (about 0.29) rather than
#' # from a Poisson fit, which need not converge on every resample.
#' comp <- compare_models(model, hurdle_comparison = TRUE, init_theta = 0.3)
#' coefficient_extractor(comp$zinb)
#' coefficient_extractor(comp$hurdle)
#' coefficient_extractor(comp$nb)
#' }
coefficient_extractor <- function(object,...){
  UseMethod('coefficient_extractor')
}


#' @rdname coefficient_extractor
#' @param component Which component should be extracted
#' @param exclude_degenerate Drop bootstrap replicates flagged degenerate
#'   (default \code{TRUE}); see \code{\link{evinf_control}}.
#' @export
coefficient_extractor.evzinb <- function(object, component = c('all','count','zero','evi','pareto'), exclude_degenerate = TRUE, ...){

  component <- normalize_component(component, evinf_component_choices(object, c('all','count','zero','evi','pareto')))

  object$bootstraps <- evinf_usable_bootstraps(object, exclude_degenerate)

  count_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.NB') %>% dplyr::bind_rows()
  zero_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.multinom.ZC') %>% dplyr::bind_rows()
  evi_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.multinom.PL') %>% dplyr::bind_rows()
  pareto_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.PL') %>% dplyr::bind_rows()
  # round14 A3: the scale block of an ev = "gpd" fit.
  scale_boot <- if (evinf_is_gpd(object)) {
    object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.Scale') %>% dplyr::bind_rows()
  }

  if(component == 'count'){
    return(count_boot)
  }else if(component == 'zero'){
    return(zero_boot)
  }else if(component == 'evi'){
    return(evi_boot)
  }else if(component == 'pareto'){
    return(pareto_boot)
  }else if(component == 'scale'){
    return(scale_boot)
  }else{
    dplyr::bind_rows(count_boot %>% dplyr::mutate(.component = 'count'),
                     zero_boot %>% dplyr::mutate(.component = 'zero'),
                     evi_boot %>% dplyr::mutate(.component = 'evi'),
                     pareto_boot %>% dplyr::mutate(.component = 'pareto'),
                     if (!is.null(scale_boot)) scale_boot %>% dplyr::mutate(.component = 'scale'))
  }
}

#' @rdname coefficient_extractor
#' @export
coefficient_extractor.evinb <- function(object, component = c('all','count','evi','pareto'), exclude_degenerate = TRUE, ...){

  component <- normalize_component(component, evinf_component_choices(object, c('all','count','evi','pareto')))

  object$bootstraps <- evinf_usable_bootstraps(object, exclude_degenerate)

  count_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.NB') %>% dplyr::bind_rows()
  evi_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.multinom.PL') %>% dplyr::bind_rows()
  pareto_boot <- object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.PL') %>% dplyr::bind_rows()
  # round14 A3: the scale block of an ev = "gpd" fit.
  scale_boot <- if (evinf_is_gpd(object)) {
    object$bootstraps %>% purrr::map('coef') %>% purrr::map('Beta.Scale') %>% dplyr::bind_rows()
  }

  if(component == 'count'){
    return(count_boot)
  }else if(component == 'evi'){
    return(evi_boot)
  }else if(component == 'pareto'){
    return(pareto_boot)
  }else if(component == 'scale'){
    return(scale_boot)
  }else{
    dplyr::bind_rows(count_boot %>% dplyr::mutate(.component = 'count'),
                     evi_boot %>% dplyr::mutate(.component = 'evi'),
                     pareto_boot %>% dplyr::mutate(.component = 'pareto'),
                     if (!is.null(scale_boot)) scale_boot %>% dplyr::mutate(.component = 'scale'))
  }
}

#' @rdname coefficient_extractor
#' @export
coefficient_extractor.zinbboot <- function(object, component = c('all','count','zero'), ...){

  component <- normalize_component(component, c('all','count','zero'))

  object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))

  count_boot <- object$bootstraps %>% purrr::map('coefficients') %>% purrr::map('count') %>% dplyr::bind_rows()
  zero_boot <- object$bootstraps %>% purrr::map('coefficients') %>% purrr::map('zero') %>% dplyr::bind_rows()

  if(component == 'count'){
    return(count_boot)
  }else if(component == 'zero'){
    return(zero_boot)
  }else{
    dplyr::bind_rows(count_boot %>% dplyr::mutate(.component = 'count'),
                     zero_boot %>% dplyr::mutate(.component = 'zero'))
  }
}

#' @rdname coefficient_extractor
#' @export
coefficient_extractor.hurdleboot <- function(object, component = c('all','count','zero'), ...){

  component <- normalize_component(component, c('all','count','zero'))

  object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))

  count_boot <- object$bootstraps %>% purrr::map('coefficients') %>% purrr::map('count') %>% dplyr::bind_rows()
  # round13 C1: negate onto evinf's own P(zero state) scale, matching
  # tidy.hurdleboot()'s negation of the same draws.
  zero_boot <- object$bootstraps %>% purrr::map('coefficients') %>% purrr::map('zero') %>% dplyr::bind_rows() %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ -.x))

  if(component == 'count'){
    return(count_boot)
  }else if(component == 'zero'){
    return(zero_boot)
  }else{
    dplyr::bind_rows(count_boot %>% dplyr::mutate(.component = 'count'),
                     zero_boot %>% dplyr::mutate(.component = 'zero'))
  }
}

#' @rdname coefficient_extractor
#' @export
coefficient_extractor.nbboot <- function(object, ...){

  object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))

  object$bootstraps %>% purrr::map('coefficients') %>% dplyr::bind_rows()
}
