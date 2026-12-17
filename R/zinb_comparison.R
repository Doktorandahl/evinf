inv <- function(x){
  1/x
}

#' Function to compare evzinb or evinb models with zinb and nb models
#'
#' @param object A fitted evzinb or evinb model object
#' @param winsorize Should winsorizing be done in the comparisons?
#' @param razorize Should razorizing (trimming) be done in the comparisons?
#' @param cutoff_value Integer: Which observation should be used as a basis for winsorizing/razorising. E.g. 10 means that everything larger than the 10th observation will be winsorized/razorised
#' @param init_theta Optional initial value for theta in the NB specification
#' @param nb_comparison Should comparison be made with a negative binomial model?
#' @param zinb_comparison Should comparisons be made with the zinb model? Not
#'   available for \code{evinb} objects (there is no zero-inflation component); it
#'   defaults to \code{FALSE} for those, with a message, and errors if set to
#'   \code{TRUE} explicitly.
#' @param poisson_comparison Should comparison be made with a Poisson model?
#'   Defaults to \code{TRUE} when \code{object} was itself fitted with
#'   \code{family = "poisson"}, \code{FALSE} otherwise (round9 E.3);
#'   user-overridable either way.
#' @param zip_comparison Should comparisons be made with a zero-inflated
#'   Poisson (ZIP) model? Same default as \code{poisson_comparison}. Not
#'   available for \code{evinb} objects, with the same
#'   defaults-to-\code{FALSE}-with-a-message / errors-if-\code{TRUE} behaviour
#'   as \code{zinb_comparison}.
#' @param hurdle_comparison Should comparison be made with a hurdle model
#'   (\code{\link[pscl]{hurdle}}, count distribution matching \code{object}'s
#'   own -- negative binomial or Poisson -- and \code{zero.dist = "binomial"})?
#'   Defaults to \code{TRUE} when \code{object} was itself fitted with
#'   \code{family = evinf_family(zero = "hurdle")}, \code{FALSE} otherwise
#'   (round12 B1), so the comparison table can show both what the
#'   extreme-value state buys over the standard toolkit model (the ZINB/ZIP
#'   row) and what it buys over the like-for-like hurdle. Not available for
#'   \code{evinb} objects, with the same defaults-to-\code{FALSE}-with-a-
#'   message / errors-if-\code{TRUE} behaviour as \code{zinb_comparison}.
#'   \strong{Sign convention:} \code{pscl::hurdle()} fits its own zero-hurdle
#'   component on \eqn{P(Y > 0)}, while evinf's zero equation (and every
#'   other competitor's zero/zero-inflation component in this table) models
#'   \eqn{P(\text{zero state})} -- the two are exact negations of each other
#'   on the coefficient scale, not an approximation (see
#'   \code{\link{evinf_family}}). \code{tidy()}/\code{coefficient_extractor()}
#'   on the \code{$hurdle} slot report the zero component negated onto this
#'   same \eqn{P(\text{zero state})} scale (round13 C1), so a side-by-side
#'   coefficient table's zero row reads directly against every other row --
#'   \code{coef(cmp$hurdle$full_run)} gives \code{pscl::hurdle()}'s own,
#'   unnegated, coefficients.
#' @inheritParams evzinb
#'
#' @inheritSection evzinb Parallel processing
#' @inheritSection evzinb Reproducibility
#'
#' @return An object of class \code{evzinbcomp}: a list whose first element
#'   \code{model} is the original evzinb/evinb model (also returned for
#'   \code{cmp$evzinb}, its name before 0.9.4, though stored only once),
#'   followed by the compared \code{nb} / \code{zinb} / \code{hurdle} models
#'   (and their winsorized/razorized variants when requested).
#'
#'   Each competitor's \code{full_run} and bootstrap fits are the objects
#'   \code{MASS::glm.nb()}, \code{pscl::zeroinfl()} etc. return, slimmed: a
#'   fit's \code{call} names the function and the data the model was fitted
#'   to (\code{object$call$data}), so \code{update()} on a competitor refits
#'   on that data, where it is called. A bootstrap fit was fitted to a
#'   resample of it (rows \code{model$bootstraps[[i]]$boot_id}). The calls
#'   of winsorized/razorized competitors name \code{data_winsor} /
#'   \code{data_razor}: pass \code{data = cmp$nb_winsor$data} (say) to
#'   \code{update()}. A model fitted with \code{weights =} a numeric vector
#'   gives its competitors' calls that same \code{weights} expression, which
#'   \code{update()} also re-evaluates where it is called.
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
#' compare_models(model, init_theta = 0.3)
#' }
#'
#' \donttest{
#' data(hks)
#' # The default C_EV search (c_search = "profile") takes about 30 s on hks
#' # without a parallel plan (see ?evinf_control); the ascent keeps this fast.
#' # c.lim narrows its candidates to a range around the profile maximum
#' # (C_EV = 98), where the ascent finds it.
#' hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log + osvAllLagDum,
#'                   formula_pareto = ~ log1p(troopLag),
#'                   data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
#'                   control = evinf_control(c_search = "ascent",
#'                                         c.lim = c(60, 150), max.diff.par = 0.01))
#' # glm.nb() does not converge on hks (theta is about 0.04) and warns so: the
#' # negative binomial competitor cannot fit this tail, which is part of
#' # what the comparison shows.
#' cmp <- compare_models(hks_mod)
#' compare_fit(cmp)
#' }
compare_models <- function(object, nb_comparison = TRUE, zinb_comparison = TRUE,
                           poisson_comparison = identical((object$family %||% evinf_family())$count, "poisson"),
                           zip_comparison = identical((object$family %||% evinf_family())$count, "poisson"),
                           hurdle_comparison = identical((object$family %||% evinf_family())$zero, "hurdle"),
                           winsorize = FALSE, razorize = FALSE, cutoff_value=10, init_theta=NULL, multicore = NULL, ncores=NULL){
  evinf_require_pareto(object, "compare_models()")  # round14: until round 15

  if(!inherits(object, c('evzinb','evinb'))){
    stop('compare_models() requires a fitted evzinb or evinb object.')
  }

  if(inherits(object, 'evinb')){
    # round13 D: collect the defaulted argument names and emit one message
    # naming all of them, instead of one identical message per argument.
    # stop() on an explicit TRUE keeps its own exact text, per argument.
    defaulted_args <- character(0)
    if(missing(zinb_comparison)){
      zinb_comparison <- FALSE
      defaulted_args <- c(defaulted_args, 'zinb_comparison')
    }else if(isTRUE(zinb_comparison)){
      stop('compare_models(): zinb_comparison is not available for evinb objects. There is no zero-inflation component to compare.')
    }
    if(missing(zip_comparison)){
      zip_comparison <- FALSE
      defaulted_args <- c(defaulted_args, 'zip_comparison')
    }else if(isTRUE(zip_comparison)){
      stop('compare_models(): zip_comparison is not available for evinb objects. There is no zero-inflation component to compare.')
    }
    if(missing(hurdle_comparison)){
      hurdle_comparison <- FALSE
      defaulted_args <- c(defaulted_args, 'hurdle_comparison')
    }else if(isTRUE(hurdle_comparison)){
      stop('compare_models(): hurdle_comparison is not available for evinb objects. There is no zero-inflation component to compare.')
    }
    if(length(defaulted_args) > 0){
      message('compare_models(): evinb models have no zero-inflation component; setting ',
              paste(defaulted_args, collapse = ', '), ' = FALSE.')
    }
  }

  # round10 0.2 (review §2): every competitor fit was unweighted, so a
  # weighted evzinb()/evinb() fit's AIC/BIC comparisons were between a
  # weighted and an unweighted likelihood. object$weights_col (NULL when
  # unweighted) already names a column of object$data$data -- and of every
  # data frame derived from it below, since winsorising/razorising only
  # mutate or subset rows -- so cmp_fit() below references it by name via
  # do.call() rather than passing the weight *vector* directly: glm()/
  # glm.nb()/zeroinfl() re-resolve `weights` against environment(formula)
  # when it is not found in `data`, not against the caller's frame, once
  # model.frame()'s NSE machinery runs inside the try() these are wrapped
  # in, so a vector held in a local variable fails to resolve there.
  wcol <- object$weights_col
  # round13g B1: the fit's $call names the function and the data (see
  # evinf_competitor_fit()); `data_expr` is what the call shows as `data`.
  data_expr_model <- object$call$data %||% quote(data)
  # round13h A2: with a raw weights vector, wcol is `.evinf_weights`, which the
  # user's data lacks; a competitor fitted on the model's data shows the user's
  # own weights expression in its call instead (NULL for a model fitted before
  # 13h: the call keeps `.evinf_weights`). Winsorised / razorised competitors
  # keep `.evinf_weights`, which resolves in the documented
  # `data = cmp$<name>$data`.
  weights_expr_model <- object$weights_expr
  cmp_fit <- function(fn, args, data_expr = data_expr_model,
                      call_weights = if (missing(data_expr)) weights_expr_model) {
    data <- args$data
    args$data <- NULL
    try(evinf_competitor_call_weights(
      evinf_competitor_fit(fn, args, data, data_expr, wcol), call_weights
    ))
  }

  deparse_rhs <- function(f){
    if(is.null(f)) return('1')
    rhs <- if(length(f) == 3L) f[[3]] else f[[2]]
    paste(deparse(rhs), collapse = ' ')
  }

  dv_f <- all.vars(object$formulas$formula_nb)[1]
  rhs_nb <- deparse_rhs(object$formulas$formula_nb)
  rhs_zi <- deparse_rhs(object$formulas$formula_zi)

  # round13c B: the two-part competitor formulas live in the user's model
  # formula environment, so their variables resolve where the user's own call
  # resolved them. Built with as.formula()'s default they enclosed this frame,
  # which holds `object` and so every evinf bootstrap replicate: each chunk
  # evinf_pmap() dispatched, and the returned comparison object (through the
  # competitor fits' terms), carried all of them.
  fenv <- environment(object$formulas$formula_nb) %||% parent.frame()

if(zinb_comparison){
  f_zinb <- as.formula(paste(dv_f, '~', rhs_nb, '|', rhs_zi), env = fenv)
}
if(zip_comparison){
  f_zip <- as.formula(paste(dv_f, '~', rhs_nb, '|', rhs_zi), env = fenv)
}
if(hurdle_comparison){
  f_hurdle <- as.formula(paste(dv_f, '~', rhs_nb, '|', rhs_zi), env = fenv)
  # round12 B1: match the hurdle competitor's count distribution to the
  # fitted model's own (Poisson stays Poisson; every other count family in
  # evinf is negative-binomial-based).
  hurdle_dist <- if (identical((object$family %||% evinf_family())$count, "poisson")) "poisson" else "negbin"
}
  if(nb_comparison){
    if(!is.null(init_theta)){
  full_nb <- cmp_fit(quote(MASS::glm.nb), list(formula = object$formulas$formula_nb, data = object$data$data, init.theta = init_theta))
    }else{
      full_nb <- cmp_fit(quote(MASS::glm.nb), list(formula = object$formulas$formula_nb, data = object$data$data))
    }
  }
  if(zinb_comparison){
  full_zinb <- cmp_fit(quote(pscl::zeroinfl), list(formula = f_zinb, data = object$data$data, dist = 'negbin'))
  }
  if(poisson_comparison){
  full_poisson <- cmp_fit(quote(stats::glm), list(formula = object$formulas$formula_nb, data = object$data$data, family = quote(stats::poisson())))
  }
  if(zip_comparison){
  full_zip <- cmp_fit(quote(pscl::zeroinfl), list(formula = f_zip, data = object$data$data, dist = 'poisson'))
  }
  if(hurdle_comparison){
  full_hurdle <- cmp_fit(quote(pscl::hurdle), list(formula = f_hurdle, data = object$data$data, dist = hurdle_dist, zero.dist = 'binomial'))
  }

  if(winsorize){
  #data_winsor <- object$data$data %>% dplyr::mutate(osvAll = dplyr::case_when(osvAll > sort(object$data$data$osvAll,decreasing=T)[cutoff_value] ~ sort(object$data$data$osvAll,decreasing=T)[cutoff_value],
  #                                                         T ~ osvAll))
    data_winsor <- object$data$data
    data_winsor[[dv_f]][which(data_winsor[dv_f]>sort(dplyr::pull(data_winsor[dv_f]),decreasing = T)[cutoff_value])] <- sort(dplyr::pull(data_winsor[dv_f]),decreasing = T)[cutoff_value]
  if(nb_comparison){
    if(!is.null(init_theta)){
  full_nb_winsor <- cmp_fit(quote(MASS::glm.nb), list(formula = object$formulas$formula_nb, data = data_winsor, init.theta = init_theta), data_expr = quote(data_winsor))
    }else{
      full_nb_winsor <- cmp_fit(quote(MASS::glm.nb), list(formula = object$formulas$formula_nb, data = data_winsor), data_expr = quote(data_winsor))
    }
  }
  if(zinb_comparison){
  full_zinb_winsor <- cmp_fit(quote(pscl::zeroinfl), list(formula = f_zinb, data = data_winsor, dist = 'negbin'), data_expr = quote(data_winsor))
  }
  if(poisson_comparison){
  full_poisson_winsor <- cmp_fit(quote(stats::glm), list(formula = object$formulas$formula_nb, data = data_winsor, family = quote(stats::poisson())), data_expr = quote(data_winsor))
  }
  if(zip_comparison){
  full_zip_winsor <- cmp_fit(quote(pscl::zeroinfl), list(formula = f_zip, data = data_winsor, dist = 'poisson'), data_expr = quote(data_winsor))
  }
  if(hurdle_comparison){
  full_hurdle_winsor <- cmp_fit(quote(pscl::hurdle), list(formula = f_hurdle, data = data_winsor, dist = hurdle_dist, zero.dist = 'binomial'), data_expr = quote(data_winsor))
  }
  }
  if(razorize){
  # audit0.10 §1.5: keep_rows is reused below so boot_refit_one() can map a
  # bootstrap resample (indexed into the full data) onto data_razor's own
  # (fewer, renumbered) rows.
  y_full_for_razor <- dplyr::pull(object$data$data[dv_f])
  keep_rows <- which(y_full_for_razor < sort(y_full_for_razor,decreasing=T)[cutoff_value])
  data_razor <- object$data$data[keep_rows, ]
  if(nb_comparison){
    if(!is.null(init_theta)){
  full_nb_razor <- cmp_fit(quote(MASS::glm.nb), list(formula = object$formulas$formula_nb, data = data_razor, init.theta = init_theta), data_expr = quote(data_razor))
    }else{
      full_nb_razor <- cmp_fit(quote(MASS::glm.nb), list(formula = object$formulas$formula_nb, data = data_razor), data_expr = quote(data_razor))

    }
  }
  if(zinb_comparison){
  full_zinb_razor <- cmp_fit(quote(pscl::zeroinfl), list(formula = f_zinb, data = data_razor, dist = 'negbin'), data_expr = quote(data_razor))
  }
  if(poisson_comparison){
  full_poisson_razor <- cmp_fit(quote(stats::glm), list(formula = object$formulas$formula_nb, data = data_razor, family = quote(stats::poisson())), data_expr = quote(data_razor))
  }
  if(zip_comparison){
  full_zip_razor <- cmp_fit(quote(pscl::zeroinfl), list(formula = f_zip, data = data_razor, dist = 'poisson'), data_expr = quote(data_razor))
  }
  if(hurdle_comparison){
  full_hurdle_razor <- cmp_fit(quote(pscl::hurdle), list(formula = f_hurdle, data = data_razor, dist = hurdle_dist, zero.dist = 'binomial'), data_expr = quote(data_razor))
  }
  }
  # One spec per family member: its (winsorised / razorised) data set, the
  # full-data fit computed above, and just enough to refit it on a resample
  # (no closures over `object`, so parallel workers get a small spec).
  fmls <- object$formulas
  # audit0.10 §1.5: the original (unwinsorised, unrazorised) response, so OOB
  # error is always computed against the real outcome regardless of what
  # `data` holds. For razorised specs it is subset to keep_rows below so it
  # stays aligned with data_razor's own row positions.
  y_orig_full <- dplyr::pull(object$data$data[dv_f])
  mk <- function(type, cls, data, full, keep = NULL, fitted_on = "model") {
    data_expr <- switch(fitted_on, model = data_expr_model,
                        winsor = quote(data_winsor), razor = quote(data_razor))
    list(class = cls, type = type, data = data, full = full, fitted_on = fitted_on,
         data_expr = data_expr,
         formulas = fmls, f_zinb = if (type == "zinb") f_zinb else NULL,
         f_zip = if (type == "zip") f_zip else NULL,
         f_hurdle = if (type == "hurdle") f_hurdle else NULL,
         hurdle_dist = if (type == "hurdle") hurdle_dist else NULL,
         has_init_theta = !is.null(init_theta), init_theta = init_theta,
         keep = keep, weights_col = wcol,
         call_weights = if (fitted_on == "model") weights_expr_model,
         y_orig = if (is.null(keep)) y_orig_full else y_orig_full[keep])
  }
  specs <- list()
  if (nb_comparison)      specs$nb      <- mk("nb",      "nbboot",      object$data$data, full_nb)
  if (zinb_comparison)    specs$zinb    <- mk("zinb",    "zinbboot",    object$data$data, full_zinb)
  if (poisson_comparison) specs$poisson <- mk("poisson", "poissonboot", object$data$data, full_poisson)
  if (zip_comparison)     specs$zip     <- mk("zip",     "zipboot",     object$data$data, full_zip)
  if (hurdle_comparison)  specs$hurdle  <- mk("hurdle",  "hurdleboot",  object$data$data, full_hurdle)
  if (winsorize && nb_comparison)      specs$nb_winsor      <- mk("nb",      "nbboot",      data_winsor, full_nb_winsor, fitted_on = "winsor")
  if (winsorize && zinb_comparison)    specs$zinb_winsor    <- mk("zinb",    "zinbboot",    data_winsor, full_zinb_winsor, fitted_on = "winsor")
  if (winsorize && poisson_comparison) specs$poisson_winsor <- mk("poisson", "poissonboot", data_winsor, full_poisson_winsor, fitted_on = "winsor")
  if (winsorize && zip_comparison)     specs$zip_winsor     <- mk("zip",     "zipboot",     data_winsor, full_zip_winsor, fitted_on = "winsor")
  if (winsorize && hurdle_comparison)  specs$hurdle_winsor  <- mk("hurdle",  "hurdleboot",  data_winsor, full_hurdle_winsor, fitted_on = "winsor")
  if (razorize && nb_comparison)      specs$nb_razor      <- mk("nb",      "nbboot",      data_razor, full_nb_razor, keep = keep_rows, fitted_on = "razor")
  if (razorize && zinb_comparison)    specs$zinb_razor    <- mk("zinb",    "zinbboot",    data_razor, full_zinb_razor, keep = keep_rows, fitted_on = "razor")
  if (razorize && poisson_comparison) specs$poisson_razor <- mk("poisson", "poissonboot", data_razor, full_poisson_razor, keep = keep_rows, fitted_on = "razor")
  if (razorize && zip_comparison)     specs$zip_razor     <- mk("zip",     "zipboot",     data_razor, full_zip_razor, keep = keep_rows, fitted_on = "razor")
  if (razorize && hurdle_comparison)  specs$hurdle_razor  <- mk("hurdle",  "hurdleboot",  data_razor, full_hurdle_razor, keep = keep_rows, fitted_on = "razor")

  fam <- evinf_with_plan(multicore, ncores, {
    boot_refit_family(specs, object$bootstraps, object$boot_seeds[[1]])
  })

  out <- c(list(model = object), fam)
  # round13g B3: the pre-0.9.4 name of the first slot, `evzinb`, is no longer
  # stored (it held the model a second time); `$.evzinbcomp` and
  # `[[.evzinbcomp` return `model` for it.
  # round13f C3: the data the competitors were fitted to, stored once here
  # rather than on every competitor: the model's own data under "model"
  # (object$data$data), and the winsorised / razorised copies the variants
  # were fitted to, in the attribute "competitor_data" (an element would be
  # taken for a competitor by every loop over the result). `$.evzinbcomp` /
  # `[[.evzinbcomp` attach a competitor's data to it when it is taken out,
  # so predict() without newdata works.
  cdat <- list()
  if (winsorize) cdat$winsor <- data_winsor
  if (razorize) cdat$razor <- data_razor
  attr(out, "competitor_data") <- cdat
  class(out) <- 'evzinbcomp'
  return(out)
}

# Refit one bootstrap resample under one family spec (top-level so parallel
# workers do not receive the calling frame).
boot_refit_one <- function(sp, boot_id) {
  if (!is.null(sp$keep)) {
    # audit0.10 §1.5: boot_id indexes the full model data, but sp$data is
    # data_razor with fewer, renumbered rows. Keep only the drawn rows that
    # survived razorising and renumber them to data_razor's own positions;
    # inner_nb()/inner_zinb() then get the OOB set right "for free" via
    # ordinary negative indexing (data[-boot_id, ]).
    boot_id <- match(boot_id[boot_id %in% sp$keep], sp$keep)
  }
  b_stub <- list(boot_id = boot_id)
  evinf_competitor_call_weights(boot_refit_inner(sp, b_stub), sp$call_weights)
}

boot_refit_inner <- function(sp, b_stub) {
  if (sp$type == "nb") {
    if (sp$has_init_theta) {
      try(inner_nb(b_stub, sp$data, sp$formulas, sp$init_theta, sp$y_orig, sp$weights_col, sp$data_expr), silent = TRUE)
    } else {
      try(inner_nb(b_stub, sp$data, sp$formulas, y_orig = sp$y_orig, weights_col = sp$weights_col, data_expr = sp$data_expr), silent = TRUE)
    }
  } else if (sp$type == "poisson") {
    try(inner_poisson(b_stub, sp$data, sp$formulas, sp$y_orig, sp$weights_col, sp$data_expr), silent = TRUE)
  } else if (sp$type == "zip") {
    try(inner_zip(b_stub, sp$data, sp$formulas, sp$f_zip, sp$y_orig, sp$weights_col, sp$data_expr), silent = TRUE)
  } else if (sp$type == "hurdle") {
    try(inner_hurdle(b_stub, sp$data, sp$formulas, sp$f_hurdle, sp$hurdle_dist, sp$y_orig, sp$weights_col, sp$data_expr), silent = TRUE)
  } else {
    try(inner_zinb(b_stub, sp$data, sp$formulas, sp$f_zinb, sp$y_orig, sp$weights_col, sp$data_expr), silent = TRUE)
  }
}

# One (spec, bootstrap resample) cell of boot_refit_family()'s grid, as mapped
# by evinf_pmap() (round13b B2): top level so the mapped function encloses
# nothing but the evinf namespace -- defined inline it enclosed
# boot_refit_family()'s frame, and so `boots`, every bootstrap replicate.
boot_refit_grid_one <- function(k, grid, specs, boot_ids) {
  boot_refit_one(specs[[grid$si[k]]], boot_ids[[grid$bi[k]]])
}

# Refit every family member (nb / zinb + winsorised / razorised variants) on
# every bootstrap resample, in one parallel pass over the (spec x bootstrap)
# grid (audit 4.1, round 5).
#
# @param specs Named list of family specs (see mk() in compare_models()).
# @param boots The \code{object$bootstraps} list (only \code{$boot_id} is used).
# @param seed Integer seed for evinf_pmap().
# @return A named list mirroring \code{specs}; each element is
#   \code{list(full_run, bootstraps)} with class \code{"nbboot"} / \code{"zinbboot"}.
# @noRd
boot_refit_family <- function(specs, boots, seed) {
  boot_ids <- purrr::map(boots, "boot_id")
  nb <- length(boot_ids)
  grid <- expand.grid(si = seq_along(specs), bi = seq_len(nb))

  flat <- evinf_pmap(
    seq_len(nrow(grid)),
    boot_refit_grid_one,
    grid = grid, specs = specs, boot_ids = boot_ids,
    seed = seed, label = "compare_models refit"
  )

  stats::setNames(lapply(seq_along(specs), function(si) {
    sp <- specs[[si]]
    fitted <- flat[grid$si == si]
    names(fitted) <- names(boots)
    fitted <- purrr::map(fitted, mr_inner)
    # round13e C1: predict() without newdata rebuilds the design from the
    # data the competitor was fitted to (raw columns, not the model frame).
    # round13f C3: that data is stored once, on the compare_models() result;
    # the competitor names it by `fitted_on` (see evinf_competitor_attach()).
    structure(list(full_run = sp$full, bootstraps = fitted, fitted_on = sp$fitted_on),
              class = sp$class)
  }), names(specs))
}

# round8 0.7 (review §7): `data[-boot_id, ]` with `boot_id` of length zero
# returns zero rows (via `data[integer(0), ]`), not all of them -- a
# pathological but reachable case if razorising leaves no drawn row behind.
# Fail the same way a caught error from MASS::glm.nb()/pscl::zeroinfl()
# would, so every existing `inherits(b, "try-error")` check already handles it.
empty_boot_id_error <- function(fn_name) {
  try(stop(
    fn_name, "(): boot_id is empty for this resample (no rows survived ",
    "razorising), so data[-boot_id, ] would silently return zero rows ",
    "instead of all of them; skipping this replicate."
  ), silent = TRUE)
}

inner_nb <- function(bootstrap,data,formulas,init_theta,y_orig,weights_col=NULL,data_expr=quote(data)){
  if (length(bootstrap$boot_id) == 0) {
    return(empty_boot_id_error("inner_nb"))
  }

  data_ib <- data[bootstrap$boot_id,]
  data_oob <- data[-bootstrap$boot_id,]
  # audit0.10 §1.5: the original (unwinsorised) outcome for these OOB rows,
  # not whatever `data` currently holds (winsorised values would make the
  # winsorised OOB error incomparable to evinf's).
  dv <- y_orig[-bootstrap$boot_id]
  # round10 0.2: weights_col names a column already present in data_ib
  # (resampling rows keeps every column, weights included); referenced by
  # name via do.call() rather than as a vector, see cmp_fit() above.
  args <- list(formula = formulas$formula_nb)
  if (!missing(init_theta)) args$init.theta <- init_theta
  boot_nb <- try(evinf_competitor_fit(quote(MASS::glm.nb), args, data_ib,
                                      data_expr, weights_col), silent = TRUE)
  if(!('try-error' %in% class(boot_nb))){
  boot_nb$oob_predictions <- exp(predict(boot_nb,newdata=data_oob))
  boot_nb$oob_rmse <- sqrt(mean((dv-boot_nb$oob_predictions)^2))
  boot_nb$oob_rmsle <- sqrt(mean((log1p(dv)-log1p(boot_nb$oob_predictions))^2))
  # audit 4.7: keep the per-bootstrap fit statistics for compare_fit().
  boot_nb$fit_stats <- c(logLik = as.numeric(stats::logLik(boot_nb)),
                         npar = boot_nb$rank + 1,
                         AIC = stats::AIC(boot_nb),
                         BIC = stats::BIC(boot_nb))
  boot_nb$model <- NULL
  boot_nb$y <- NULL
  boot_nb$linear.predictors <- NULL
  boot_nb$weights <- NULL
  boot_nb$residuals <- NULL
  boot_nb$fitted.values <- NULL
  boot_nb$effects <- NULL
  }
  return(boot_nb)
}

inner_zinb <- function(bootstrap,data,formulas,f_zinb,y_orig,weights_col=NULL,data_expr=quote(data)){
  if (length(bootstrap$boot_id) == 0) {
    return(empty_boot_id_error("inner_zinb"))
  }

  data_ib <- data[bootstrap$boot_id,]
  data_oob <- data[-bootstrap$boot_id,]
  # audit0.10 §1.5: see inner_nb() -- original outcome, not `data`'s.
  dv <- y_orig[-bootstrap$boot_id]
  # Use the full two-part formula (count | zero), matching the full-sample fit
  # (audit 1.2); formulas$formula_zi alone would use the ZI regressors for both
  # parts.
  boot_zinb <- try(evinf_competitor_fit(quote(pscl::zeroinfl),
                                        list(formula = f_zinb, dist = 'negbin'),
                                        data_ib, data_expr, weights_col),
                   silent = TRUE)
  if(!('try-error' %in% class(boot_zinb))){
    boot_zinb$oob_predictions <- predict(boot_zinb,newdata=data_oob)
    boot_zinb$oob_rmse <- sqrt(mean((dv-boot_zinb$oob_predictions)^2))
    boot_zinb$oob_rmsle <- sqrt(mean((log1p(dv)-log1p(boot_zinb$oob_predictions))^2))
    # audit 4.7: keep the per-bootstrap fit statistics for compare_fit().
    ll <- stats::logLik(boot_zinb)
    boot_zinb$fit_stats <- c(logLik = as.numeric(ll),
                             npar = attr(ll, "df"),
                             AIC = stats::AIC(boot_zinb),
                             BIC = stats::BIC(boot_zinb))
    boot_zinb$model <- NULL
    boot_zinb$y <- NULL
    boot_zinb$weights <- NULL
    boot_zinb$residuals <- NULL
    boot_zinb$fitted.values <- NULL
  }
  return(boot_zinb)
}

# round9 E.3 (audit §5.5): Poisson competitor baseline, mirroring inner_nb()
# above but via glm(family = poisson()) -- no dispersion parameter, so
# npar = rank (not rank + 1).
inner_poisson <- function(bootstrap,data,formulas,y_orig,weights_col=NULL,data_expr=quote(data)){
  if (length(bootstrap$boot_id) == 0) {
    return(empty_boot_id_error("inner_poisson"))
  }

  data_ib <- data[bootstrap$boot_id,]
  data_oob <- data[-bootstrap$boot_id,]
  dv <- y_orig[-bootstrap$boot_id]
  boot_pois <- try(evinf_competitor_fit(quote(stats::glm),
                                        list(formula = formulas$formula_nb,
                                             family = quote(stats::poisson())),
                                        data_ib, data_expr, weights_col),
                   silent = TRUE)
  if(!('try-error' %in% class(boot_pois))){
  boot_pois$oob_predictions <- exp(predict(boot_pois,newdata=data_oob))
  boot_pois$oob_rmse <- sqrt(mean((dv-boot_pois$oob_predictions)^2))
  boot_pois$oob_rmsle <- sqrt(mean((log1p(dv)-log1p(boot_pois$oob_predictions))^2))
  boot_pois$fit_stats <- c(logLik = as.numeric(stats::logLik(boot_pois)),
                           npar = boot_pois$rank,
                           AIC = stats::AIC(boot_pois),
                           BIC = stats::BIC(boot_pois))
  boot_pois$model <- NULL
  boot_pois$data <- NULL  # round13g B4: glm() keeps the resampled data here
  boot_pois$y <- NULL
  boot_pois$linear.predictors <- NULL
  boot_pois$weights <- NULL
  boot_pois$residuals <- NULL
  boot_pois$fitted.values <- NULL
  boot_pois$effects <- NULL
  }
  return(boot_pois)
}

# round9 E.3: zero-inflated-Poisson competitor baseline, mirroring
# inner_zinb() above but via pscl::zeroinfl(dist = "poisson").
inner_zip <- function(bootstrap,data,formulas,f_zip,y_orig,weights_col=NULL,data_expr=quote(data)){
  if (length(bootstrap$boot_id) == 0) {
    return(empty_boot_id_error("inner_zip"))
  }

  data_ib <- data[bootstrap$boot_id,]
  data_oob <- data[-bootstrap$boot_id,]
  dv <- y_orig[-bootstrap$boot_id]
  boot_zip <- try(evinf_competitor_fit(quote(pscl::zeroinfl),
                                       list(formula = f_zip, dist = 'poisson'),
                                       data_ib, data_expr, weights_col),
                  silent = TRUE)
  if(!('try-error' %in% class(boot_zip))){
    boot_zip$oob_predictions <- predict(boot_zip,newdata=data_oob)
    boot_zip$oob_rmse <- sqrt(mean((dv-boot_zip$oob_predictions)^2))
    boot_zip$oob_rmsle <- sqrt(mean((log1p(dv)-log1p(boot_zip$oob_predictions))^2))
    ll <- stats::logLik(boot_zip)
    boot_zip$fit_stats <- c(logLik = as.numeric(ll),
                            npar = attr(ll, "df"),
                            AIC = stats::AIC(boot_zip),
                            BIC = stats::BIC(boot_zip))
    boot_zip$model <- NULL
    boot_zip$y <- NULL
    boot_zip$weights <- NULL
    boot_zip$residuals <- NULL
    boot_zip$fitted.values <- NULL
  }
  return(boot_zip)
}

# round12 B1: hurdle competitor baseline, mirroring inner_zinb()/inner_zip()
# above but via pscl::hurdle(dist = <count family>, zero.dist = "binomial").
# `dist` matches the fitted evinf model's own count state (negbin/poisson),
# resolved once in compare_models() and carried on the spec rather than
# re-derived here.
inner_hurdle <- function(bootstrap,data,formulas,f_hurdle,dist,y_orig,weights_col=NULL,data_expr=quote(data)){
  if (length(bootstrap$boot_id) == 0) {
    return(empty_boot_id_error("inner_hurdle"))
  }

  data_ib <- data[bootstrap$boot_id,]
  data_oob <- data[-bootstrap$boot_id,]
  dv <- y_orig[-bootstrap$boot_id]
  boot_hurdle <- try(evinf_competitor_fit(quote(pscl::hurdle),
                                          list(formula = f_hurdle, dist = dist,
                                               zero.dist = 'binomial'),
                                          data_ib, data_expr, weights_col),
                     silent = TRUE)
  if(!('try-error' %in% class(boot_hurdle))){
    boot_hurdle$oob_predictions <- predict(boot_hurdle,newdata=data_oob)
    boot_hurdle$oob_rmse <- sqrt(mean((dv-boot_hurdle$oob_predictions)^2))
    boot_hurdle$oob_rmsle <- sqrt(mean((log1p(dv)-log1p(boot_hurdle$oob_predictions))^2))
    ll <- stats::logLik(boot_hurdle)
    boot_hurdle$fit_stats <- c(logLik = as.numeric(ll),
                               npar = attr(ll, "df"),
                               AIC = stats::AIC(boot_hurdle),
                               BIC = stats::BIC(boot_hurdle))
    boot_hurdle$model <- NULL
    boot_hurdle$y <- NULL
    boot_hurdle$weights <- NULL
    boot_hurdle$residuals <- NULL
    boot_hurdle$fitted.values <- NULL
  }
  return(boot_hurdle)
}


# round13g B1/B2: fit a competitor model so that what it stores stays small.
#
# * $call: built as `fn(formula = <formula>, data = <data_expr>, ...)` with
#   `fn` the function's name (quote(pscl::zeroinfl), ...), not the function
#   object, and `data` the expression the user's model was fitted with
#   (object$call$data), or `data_winsor` / `data_razor`, not the data frame.
#   do.call(pscl::zeroinfl, args) put both the function and the (resampled)
#   data into every replicate's call: ~200 KB for a zeroinfl replicate on 100
#   rows. update() re-evaluates the call where it is called, so on a
#   competitor of the user's model it refits on the user's data; on a
#   winsorised / razorised one it needs `data =` (that data is
#   `cmp$<name>$data`).
# * $terms: pointed at the formula's environment, which since round 13c is
#   the user's model formula environment. pscl builds the count, zero and full
#   terms inside zeroinfl()'s / hurdle()'s own frame, which holds the model
#   frame and matrices: ~600 KB per replicate.
#
# The fit is evaluated in a small environment in which `.evinf_data` is the
# data, enclosed by the caller's frame, where do.call(fn, args) evaluated it
# before (pscl looks up `model.frame` there); then its call's `data` is
# replaced by `data_expr`. The fitted values are those of do.call(fn, args).
evinf_competitor_fit <- function(fn, args, data, data_expr, weights_col = NULL) {
  env <- new.env(parent = parent.frame())
  env$.evinf_data <- data
  cl <- as.call(c(list(fn), args["formula"], list(data = quote(.evinf_data)),
                  args[setdiff(names(args), "formula")]))
  if (!is.null(weights_col)) {
    cl$weights <- as.name(weights_col)
  }
  fit <- eval(cl, env)
  fit$call$data <- data_expr
  evinf_competitor_home_terms(fit, environment(args$formula))
}

# round13h A2: show `expr` (the user's weights expression) as the fit's
# call$weights. A failed fit (try-error) or a NULL expr is left as it is.
evinf_competitor_call_weights <- function(fit, expr) {
  if (is.null(expr) || inherits(fit, "try-error") || is.null(fit$call)) {
    return(fit)
  }
  fit$call$weights <- expr
  fit
}

# Point a fit's terms (one terms object, or pscl's list of them) at `env`.
evinf_competitor_home_terms <- function(fit, env) {
  if (is.null(env) || is.null(fit$terms)) {
    return(fit)
  }
  home <- function(tt) {
    if (inherits(tt, "terms")) {
      attr(tt, ".Environment") <- env
    }
    tt
  }
  fit$terms <- if (inherits(fit$terms, "terms")) home(fit$terms) else lapply(fit$terms, home)
  fit
}

model_remover <- function(obj){
  if('evzinb' %in% class(obj$full_run)){
    return(obj)
  }
  obj$bootstraps<-obj$bootstraps %>% purrr::map(mr_inner)

  return(obj)
}

mr_inner <- function(obj){
  if('try-error'%in%class(obj)){
    return(obj)
  }
  cl <- class(obj)
  # Keep 'qr' and 'terms': predict.nbboot()/predict.zinbboot() need them for
  # newdata predictions.
  obj <- obj[!(names(obj) %in% c('model', 'residuals', 'fitted.values',
                                 'weights', 'y', 'linear.predictors',
                                 'prior.weights'))]
  class(obj) <- cl
  return(obj)
}


# round13e C1: predict() on a competitor without `newdata` predicts for the
# data it was fitted to, rebuilt through its formula from the raw columns.
# The stored model frame (`$model`) holds the already-transformed columns, so
# re-applying the formula to it fails for a transform such as sq(x1) (no `x1`
# column) and is wrong for poly(x1, 2). A comparison object from before round
# 13e carries no `$data`; `newdata` then stays NULL, as before.
evinf_competitor_newdata <- function(object, newdata) {
  if (!is.null(newdata)) {
    return(newdata)
  }
  .subset2(object, "data")
}

# round13f C3: a competitor taken out of a compare_models() result with `$`
# or `[[` gets the data it was fitted to as `$data`, from the one copy the
# result stores (the model's data, or attr(, "competitor_data")). A result from
# round 13e stores `$data` on each competitor already; it is left as it is.
evinf_competitor_attach <- function(x, el) {
  key <- if (is.list(el)) .subset2(el, "fitted_on") else NULL
  if (is.null(key) || !is.null(.subset2(el, "data"))) {
    return(el)
  }
  el$data <- if (identical(key, "model")) {
    .subset2(x, "model")$data$data
  } else {
    attr(x, "competitor_data")[[key]]
  }
  el
}

#' @export
`$.evzinbcomp` <- function(x, name) {
  evinf_competitor_attach(x, evinf_comp_element(x, name, exact = FALSE))
}

#' @export
`[[.evzinbcomp` <- function(x, i, ...) {
  evinf_competitor_attach(x, evinf_comp_element(x, i))
}

# round13g B3: `evzinb`, the pre-0.9.4 name of the `model` slot, is no
# longer stored; asked for, it is `model`. A result saved before round 13g
# still holds its own `evzinb` element, which is returned as it is.
evinf_comp_element <- function(x, i, exact = TRUE) {
  el <- .subset2(x, i, exact = exact)
  if (is.null(el) && identical(i, "evzinb")) {
    el <- .subset2(x, "model")
  }
  el
}

# Function to obtain predicted probabilities for zeroinfl
prob_from_znb <- function(znb,
                          newdata=NULL){
if(is.null(newdata)){
  newdata <- znb$model[,-1]
}
    if(!('matrix' %in% class(newdata))){
      forms <- znb_formula_extractor(znb$formula)
      if(is(forms, 'formula')){
      xdata_zi <- model.matrix(znb_formula_extractor(znb$formula),newdata)
      }else{
        # round13 B1: znb$coefficients$zero carries the intercept, so
        # stripping column 1 here made the design matrix always one column
        # short of the coefficient vector whenever the count and zero RHSs
        # differ -- the symmetric branch above never subsets, which is why
        # this went unnoticed.
        xdata_zi <- model.matrix(forms$zi,newdata)
      }
    }else{
  xdata_zi <- cbind(1,as.matrix(newdata))
    }
    
  

  pr_zc <- exp(xdata_zi %*% znb$coefficients$zero)/(1+exp(xdata_zi %*% znb$coefficients$zero))
  pr_count <- 1-exp(xdata_zi %*% znb$coefficients$zero)/(1+exp(xdata_zi %*% znb$coefficients$zero))
  out <- tibble::tibble(pr_zc=as.numeric(pr_zc),
                pr_count = as.numeric(pr_count))
  return(out)
}

count_from_znb <- function(znb,
                           newdata=NULL){
  if(is.null(newdata)){
    newdata <- znb$model[,-1]
  }
  if(!('matrix' %in% class(newdata))){
    forms <- znb_formula_extractor(znb$formula)
    if(is(forms,'formula')){
      xdata_nb <- model.matrix(znb_formula_extractor(znb$formula),newdata)
    }else{
      # round13 B1: same fix as prob_from_znb() above -- keep the intercept.
      xdata_nb <- model.matrix(forms$nb,newdata)
    }
  }else{
    xdata_nb <- cbind(1,as.matrix(newdata))
  }
  
  count <- exp(xdata_nb %*% znb$coefficients$count)
  return(count)
}

znb_formula_extractor <- function(formula){
  tmp <- as.character(formula)[3]
  strs <- trimws(strsplit(tmp, '|', fixed = TRUE)[[1]])
  # round13c B: keep the competitor formula's own (the user's) environment.
  fenv <- environment(formula) %||% parent.frame()

  if(identical(strs[1],strs[2]) | length(strs) == 1){
    return(as.formula(paste0('~',strs[1]), env = fenv))
  }else{
    return(list(nb = as.formula(paste0('~',strs[1]), env = fenv),
                zi = as.formula(paste0('~',strs[2]), env = fenv)))
  }
}


quantiles_zinb <- function(quantile,mu,theta,p_zero){
  qnbinom(ifelse(quantile-p_zero>0,(quantile-p_zero)/(1-p_zero),0),mu=mu,size=theta)
}

quantiles_from_zinb <- function(quantile,znb,
                                newdata = NULL){


  prbs <- prob_from_znb(znb,
                        newdata = newdata)

  cnts <- count_from_znb(znb,
                         newdata = newdata)
  
  out <- quantiles_zinb(quantile,mu=cnts,theta=znb$theta,p_zero=prbs$pr_zc)

  return(out)
}



quantiles_from_nb <- function(quantile,nb,
                              newdata = NULL){

    if(is.null(newdata)){
      out <- qnbinom(quantile,mu=exp(predict(nb)),size=nb$theta)
    }else{
      out <- qnbinom(quantile,mu=exp(predict(nb,newdata=newdata)),size=nb$theta)
    }
    return(out)
}

# round9 E.3: Poisson / ZIP counterparts of quantiles_from_nb()/
# quantiles_zinb()/quantiles_from_zinb() above -- qpois() has no dispersion
# argument, so these are otherwise identical. prob_from_znb()/count_from_znb()
# are reused as-is for ZIP: neither touches the count distribution's
# dispersion, only pscl::zeroinfl()'s zero/count coefficients, which are
# structured the same way regardless of dist.
quantiles_from_poisson <- function(quantile,pois,
                                   newdata = NULL){
  if(is.null(newdata)){
    out <- qpois(quantile,lambda=exp(predict(pois)))
  }else{
    out <- qpois(quantile,lambda=exp(predict(pois,newdata=newdata)))
  }
  return(out)
}

quantiles_zip <- function(quantile,mu,p_zero){
  qpois(ifelse(quantile-p_zero>0,(quantile-p_zero)/(1-p_zero),0),lambda=mu)
}

quantiles_from_zip <- function(quantile,zip,
                               newdata = NULL){
  prbs <- prob_from_znb(zip,
                        newdata = newdata)
  cnts <- count_from_znb(zip,
                         newdata = newdata)
  out <- quantiles_zip(quantile,mu=cnts,p_zero=prbs$pr_zc)
  return(out)
}

# round12 B1: pscl::hurdle()'s zero-hurdle component models Pr(Y > 0), the
# opposite convention from pscl::zeroinfl()'s zero-inflation component
# (Pr(structural zero)) that prob_from_znb() was written for -- see
# ?evinf_family. The underlying computation (a logit-linked linear
# predictor from $coefficients$zero) is identical either way, so reuse
# prob_from_znb() and swap the two columns' labels rather than duplicate the
# model.matrix plumbing, keeping pr_zc / pr_count meaning "probability of
# the zero state" / "probability of the count state" for every competitor
# in the table (matching evinf's own predict(type = 'zi'/'count_state')).
prob_from_hurdle <- function(hrd, newdata = NULL){
  raw <- prob_from_znb(hrd, newdata = newdata)
  tibble::tibble(pr_zc = raw$pr_count, pr_count = raw$pr_zc)
}

# round12 B1: hurdle counterparts of quantiles_zinb()/quantiles_zip(). A
# hurdle's count component is *zero-truncated* -- every zero comes from the
# hurdle, none from the count process -- unlike the zero-inflation mixture,
# where the count component's own zero mass is folded into F(0). Inverting
# the hurdle CDF therefore has to route the target probability through the
# untruncated distribution's own zero mass (q0) before calling qnbinom()/
# qpois(), rather than a plain linear rescaling by (1 - p_zero).
quantiles_hurdle_nb <- function(quantile, mu, theta, p_zero){
  q0 <- stats::dnbinom(0, mu = mu, size = theta)
  target <- q0 + (1 - q0) * pmax(quantile - p_zero, 0) / (1 - p_zero)
  ifelse(quantile - p_zero > 0, stats::qnbinom(target, mu = mu, size = theta), 0)
}

quantiles_hurdle_pois <- function(quantile, mu, p_zero){
  q0 <- stats::dpois(0, lambda = mu)
  target <- q0 + (1 - q0) * pmax(quantile - p_zero, 0) / (1 - p_zero)
  ifelse(quantile - p_zero > 0, stats::qpois(target, lambda = mu), 0)
}

quantiles_from_hurdle <- function(quantile, hrd, newdata = NULL){
  prbs <- prob_from_hurdle(hrd, newdata = newdata)
  cnts <- count_from_znb(hrd, newdata = newdata)
  if (identical(hrd$dist$count, "negbin")) {
    quantiles_hurdle_nb(quantile, mu = cnts, theta = hrd$theta, p_zero = prbs$pr_zc)
  } else {
    quantiles_hurdle_pois(quantile, mu = cnts, p_zero = prbs$pr_zc)
  }
}


#' Prediction for zinbboot
#'
#' @param object a fitted zinbboot object
#' @param newdata Data to make predictions on
#' @param type What prediction should be computed? One of \code{"predicted"},
#'   \code{"counts"}, \code{"zi"}, \code{"count_state"}, \code{"states"},
#'   \code{"all"} or \code{"quantile"}. (A zero-inflated negative binomial has no
#'   extreme-value state, so \code{"evinf"} is not accepted.)
#' @param pred Prediction type, 'original', 'bootstrap_median', or 'bootstrap_mean'
#' @param quantile Quantile for quantile prediction
#' @param confint Should confidence intervals be created?
#' @param conf_level Confidence level when predicting with CIs
#' @param ci_type The bootstrap interval: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}}. All but the percentile are centred on the original fit's prediction.
#' @param ... Not used
#' 
#' @importFrom rlang :=
#'
#' @return Predictions from zinbboot
#' @export
predict.zinbboot <- function(object,newdata=NULL, type = c('predicted','counts','zi','count_state','states','all', 'quantile'), pred = c('original','bootstrap_median','bootstrap_mean'),quantile=NULL,confint=FALSE, conf_level=0.9,ci_type = c('percentile','basic','normal','bc'),...){
  
  pred <- match.arg(pred, c('original','bootstrap_median','bootstrap_mean'))
  ci_type <- match.arg(ci_type)
  
  type <- match.arg(type,c('predicted','counts','zi','count_state','states','all', 'quantile'))

  newdata <- evinf_competitor_newdata(object, newdata)  # round13e C1
  
  if(type %in% c('states','all') & confint){
    stop('Confidence interval prediction only available for vector outputs')
  }
  
  if(pred %in% c('bootstrap_median','bootstrap_mean') | confint){
    object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))    
    nboots <- length(object$bootstraps)
    if(is.null(newdata)){
      newdata <- object$full_run$model
    }
    prbs_boot <- purrr::map(object$bootstraps, function(b)
      dplyr::bind_cols(prob_from_znb(b, newdata = newdata),
                       tibble::tibble(id = 1:nrow(newdata))))
    cnts_boot <- purrr::map(object$bootstraps, function(b)
      dplyr::bind_cols(tibble::tibble(count = count_from_znb(b, newdata = newdata)),
                       tibble::tibble(id = 1:nrow(newdata))))

    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q_boot <- purrr::map(object$bootstraps, function(b)
          tibble::tibble(q = quantiles_from_zinb(quantile, b, newdata = newdata),
                         id = 1:nrow(newdata)))
      }else{
        q_boot <- NULL
      }
    }else{
      q_boot <- NULL
    }

    prediction_boot <- purrr::map(object$bootstraps, function(b)
      tibble::tibble(pred = predict(b, type = 'r', newdata = newdata),
                     id = 1:nrow(newdata)))

  }
  
  
  if(pred == 'original'){
    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q <- quantiles_from_zinb(quantile,object$full_run,newdata = newdata)
      }else{
        q <- NULL
      }
    }
    ## Estimate component probabilities for all individuals
    prbs <- prob_from_znb(object$full_run,
                             newdata = newdata)
    ## Estimate mu_nb for all individuals
    cnts <- tibble::tibble(count = as.numeric(count_from_znb(object$full_run,
                               newdata = newdata)))

    predicted <- if(is.null(newdata)){
      predict(object$full_run, type = 'r')
    }else{
      predict(object$full_run, type = 'r', newdata = newdata)
    }

  }else if(pred=='bootstrap_median'){
    prbs <- prbs_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(median) %>% dplyr::select(-"id")
    cnts <- cnts_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(median) %>% dplyr::select(-"id")
    
    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(median) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = median(.data$pred)) %>% dplyr::pull(.data$predicted)
    
  }else if(pred=='bootstrap_mean'){
    warning('Bootstrapped mean predictions are experimental and may yield infinite values')
    prbs <- prbs_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(mean) %>% dplyr::select(-"id")
    cnts <- cnts_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(mean) %>% dplyr::select(-"id")
  
    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(mean) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = mean(.data$pred)) %>% dplyr::pull(.data$predicted)
  
  }
  
  
  if(confint){
    if(type %in% c('states','all')){
      stop("Confidence interval prediction only available for vector predictions (not 'states' or 'all')")
    }
    # round13i B1: every interval type but the percentile is centred on the
    # original fit's prediction.
    theta_ci <- if (ci_type != 'percentile') {
      stats::predict(object, newdata = newdata, type = type, pred = 'original',
                     quantile = quantile)
    }
    
    if(type == 'predicted'){
      ci <- evinf_ci_by_id(prediction_boot, "pred", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(predicted=predicted),ci))
    }
   
    if(type == 'counts'){
      ci <- evinf_ci_by_id(cnts_boot, "count", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(count=cnts$count),ci))
      
    }
    if(type == 'zi'){
      ci <- evinf_ci_by_id(prbs_boot, "pr_zc", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(pr_zc=prbs$pr_zc),ci))
    }
  
    if(type == 'count_state'){
      ci <- evinf_ci_by_id(prbs_boot, "pr_count", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(pr_count=prbs$pr_count),ci))
    }
    if(type == 'quantile'){
      warning('Confidence interval prediction with Quantiles may yield unstable results')
      ci <- evinf_ci_by_id(q_boot, "q", conf_level, ci_type, theta_ci)
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(!!q_name:=q),ci))
    }
    
  }else{
    if(type == "predicted"){
      return(predicted)
    }
    if(type == "counts"){
      return(cnts$count)
    }
    if(type == "zi"){
      return(prbs$pr_zc)
    }
    if(type == "count_state"){
      return(prbs$pr_count)
    }
    if(type == 'states'){
      return(prbs)
    }
    if(type == 'quantile'){
      return(q)
    }
    if(type == 'all'){
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(predicted = predicted,
                                             !!q_name := q,
                                             prbs,cnts)))
    }
  }

}

#' Prediction for hurdleboot
#'
#' @param object a fitted hurdleboot object
#' @param newdata Data to make predictions on
#' @param type What prediction should be computed? One of \code{"predicted"},
#'   \code{"counts"}, \code{"zi"}, \code{"count_state"}, \code{"states"},
#'   \code{"all"} or \code{"quantile"}. \code{"zi"} / \code{"count_state"} are
#'   \eqn{P(\text{zero state})} / \eqn{P(\text{count state})} -- the same
#'   direction as \code{predict.zinbboot()} and \code{evzinb}'s own
#'   \code{predict(type = "zi"/"count_state")} -- even though
#'   \code{pscl::hurdle()}'s own zero-hurdle component is fit in the opposite
#'   direction (\eqn{P(Y > 0)}; see \code{\link{evinf_family}}). (A hurdle
#'   model has no extreme-value state, so \code{"evinf"} is not accepted.)
#' @param pred Prediction type, 'original', 'bootstrap_median', or 'bootstrap_mean'
#' @param quantile Quantile for quantile prediction
#' @param confint Should confidence intervals be created?
#' @param conf_level Confidence level when predicting with CIs
#' @param ci_type The bootstrap interval: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}}. All but the percentile are centred on the original fit's prediction.
#' @param ... Not used
#'
#' @importFrom rlang :=
#'
#' @return Predictions from hurdleboot
#' @export
predict.hurdleboot <- function(object,newdata=NULL, type = c('predicted','counts','zi','count_state','states','all', 'quantile'), pred = c('original','bootstrap_median','bootstrap_mean'),quantile=NULL,confint=FALSE, conf_level=0.9,ci_type = c('percentile','basic','normal','bc'),...){

  pred <- match.arg(pred, c('original','bootstrap_median','bootstrap_mean'))
  ci_type <- match.arg(ci_type)

  type <- match.arg(type,c('predicted','counts','zi','count_state','states','all', 'quantile'))

  newdata <- evinf_competitor_newdata(object, newdata)  # round13e C1

  if(type %in% c('states','all') & confint){
    stop('Confidence interval prediction only available for vector outputs')
  }

  if(pred %in% c('bootstrap_median','bootstrap_mean') | confint){
    object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))
    nboots <- length(object$bootstraps)
    if(is.null(newdata)){
      newdata <- object$full_run$model
    }
    prbs_boot <- purrr::map(object$bootstraps, function(b)
      dplyr::bind_cols(prob_from_hurdle(b, newdata = newdata),
                       tibble::tibble(id = 1:nrow(newdata))))
    cnts_boot <- purrr::map(object$bootstraps, function(b)
      dplyr::bind_cols(tibble::tibble(count = count_from_znb(b, newdata = newdata)),
                       tibble::tibble(id = 1:nrow(newdata))))

    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q_boot <- purrr::map(object$bootstraps, function(b)
          tibble::tibble(q = quantiles_from_hurdle(quantile, b, newdata = newdata),
                         id = 1:nrow(newdata)))
      }else{
        q_boot <- NULL
      }
    }else{
      q_boot <- NULL
    }

    prediction_boot <- purrr::map(object$bootstraps, function(b)
      tibble::tibble(pred = predict(b, type = 'r', newdata = newdata),
                     id = 1:nrow(newdata)))

  }


  if(pred == 'original'){
    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q <- quantiles_from_hurdle(quantile,object$full_run,newdata = newdata)
      }else{
        q <- NULL
      }
    }
    ## Estimate component probabilities for all individuals
    prbs <- prob_from_hurdle(object$full_run,
                             newdata = newdata)
    ## Estimate mu_nb for all individuals
    cnts <- tibble::tibble(count = as.numeric(count_from_znb(object$full_run,
                               newdata = newdata)))

    predicted <- if(is.null(newdata)){
      predict(object$full_run, type = 'r')
    }else{
      predict(object$full_run, type = 'r', newdata = newdata)
    }

  }else if(pred=='bootstrap_median'){
    prbs <- prbs_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(median) %>% dplyr::select(-"id")
    cnts <- cnts_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(median) %>% dplyr::select(-"id")

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(median) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }

    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = median(.data$pred)) %>% dplyr::pull(.data$predicted)

  }else if(pred=='bootstrap_mean'){
    warning('Bootstrapped mean predictions are experimental and may yield infinite values')
    prbs <- prbs_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(mean) %>% dplyr::select(-"id")
    cnts <- cnts_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(mean) %>% dplyr::select(-"id")

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(mean) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = mean(.data$pred)) %>% dplyr::pull(.data$predicted)

  }


  if(confint){
    if(type %in% c('states','all')){
      stop("Confidence interval prediction only available for vector predictions (not 'states' or 'all')")
    }
    # round13i B1: every interval type but the percentile is centred on the
    # original fit's prediction.
    theta_ci <- if (ci_type != 'percentile') {
      stats::predict(object, newdata = newdata, type = type, pred = 'original',
                     quantile = quantile)
    }

    if(type == 'predicted'){
      ci <- evinf_ci_by_id(prediction_boot, "pred", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(predicted=predicted),ci))
    }

    if(type == 'counts'){
      ci <- evinf_ci_by_id(cnts_boot, "count", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(count=cnts$count),ci))

    }
    if(type == 'zi'){
      ci <- evinf_ci_by_id(prbs_boot, "pr_zc", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(pr_zc=prbs$pr_zc),ci))
    }

    if(type == 'count_state'){
      ci <- evinf_ci_by_id(prbs_boot, "pr_count", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(pr_count=prbs$pr_count),ci))
    }
    if(type == 'quantile'){
      warning('Confidence interval prediction with Quantiles may yield unstable results')
      ci <- evinf_ci_by_id(q_boot, "q", conf_level, ci_type, theta_ci)
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(!!q_name:=q),ci))
    }

  }else{
    if(type == "predicted"){
      return(predicted)
    }
    if(type == "counts"){
      return(cnts$count)
    }
    if(type == "zi"){
      return(prbs$pr_zc)
    }
    if(type == "count_state"){
      return(prbs$pr_count)
    }
    if(type == 'states'){
      return(prbs)
    }
    if(type == 'quantile'){
      return(q)
    }
    if(type == 'all'){
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(predicted = predicted,
                                             !!q_name := q,
                                             prbs,cnts)))
    }
  }

}

#' Prediction for zipboot
#'
#' @param object a fitted zipboot object
#' @param newdata Data to make predictions on
#' @param type What prediction should be computed? One of \code{"predicted"},
#'   \code{"counts"}, \code{"zi"}, \code{"count_state"}, \code{"states"},
#'   \code{"all"} or \code{"quantile"}. (A zero-inflated Poisson has no
#'   extreme-value state, so \code{"evinf"} is not accepted.)
#' @param pred Prediction type, 'original', 'bootstrap_median', or 'bootstrap_mean'
#' @param quantile Quantile for quantile prediction
#' @param confint Should confidence intervals be created?
#' @param conf_level Confidence level when predicting with CIs
#' @param ci_type The bootstrap interval: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}}. All but the percentile are centred on the original fit's prediction.
#' @param ... Not used
#'
#' @importFrom rlang :=
#'
#' @return Predictions from zipboot
#' @export
predict.zipboot <- function(object,newdata=NULL, type = c('predicted','counts','zi','count_state','states','all', 'quantile'), pred = c('original','bootstrap_median','bootstrap_mean'),quantile=NULL,confint=FALSE, conf_level=0.9,ci_type = c('percentile','basic','normal','bc'),...){

  pred <- match.arg(pred, c('original','bootstrap_median','bootstrap_mean'))
  ci_type <- match.arg(ci_type)

  type <- match.arg(type,c('predicted','counts','zi','count_state','states','all', 'quantile'))

  newdata <- evinf_competitor_newdata(object, newdata)  # round13e C1

  if(type %in% c('states','all') & confint){
    stop('Confidence interval prediction only available for vector outputs')
  }

  if(pred %in% c('bootstrap_median','bootstrap_mean') | confint){
    object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))
    nboots <- length(object$bootstraps)
    if(is.null(newdata)){
      newdata <- object$full_run$model
    }
    prbs_boot <- purrr::map(object$bootstraps, function(b)
      dplyr::bind_cols(prob_from_znb(b, newdata = newdata),
                       tibble::tibble(id = 1:nrow(newdata))))
    cnts_boot <- purrr::map(object$bootstraps, function(b)
      dplyr::bind_cols(tibble::tibble(count = count_from_znb(b, newdata = newdata)),
                       tibble::tibble(id = 1:nrow(newdata))))

    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q_boot <- purrr::map(object$bootstraps, function(b)
          tibble::tibble(q = quantiles_from_zip(quantile, b, newdata = newdata),
                         id = 1:nrow(newdata)))
      }else{
        q_boot <- NULL
      }
    }else{
      q_boot <- NULL
    }

    prediction_boot <- purrr::map(object$bootstraps, function(b)
      tibble::tibble(pred = predict(b, type = 'r', newdata = newdata),
                     id = 1:nrow(newdata)))

  }


  if(pred == 'original'){
    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q <- quantiles_from_zip(quantile,object$full_run,newdata = newdata)
      }else{
        q <- NULL
      }
    }
    ## Estimate component probabilities for all individuals
    prbs <- prob_from_znb(object$full_run,
                             newdata = newdata)
    ## Estimate mu_nb for all individuals
    cnts <- tibble::tibble(count = as.numeric(count_from_znb(object$full_run,
                               newdata = newdata)))

    predicted <- if(is.null(newdata)){
      predict(object$full_run, type = 'r')
    }else{
      predict(object$full_run, type = 'r', newdata = newdata)
    }

  }else if(pred=='bootstrap_median'){
    prbs <- prbs_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(median) %>% dplyr::select(-"id")
    cnts <- cnts_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(median) %>% dplyr::select(-"id")

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(median) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }

    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = median(.data$pred)) %>% dplyr::pull(.data$predicted)

  }else if(pred=='bootstrap_mean'){
    warning('Bootstrapped mean predictions are experimental and may yield infinite values')
    prbs <- prbs_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(mean) %>% dplyr::select(-"id")
    cnts <- cnts_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
      dplyr::summarize_all(mean) %>% dplyr::select(-"id")

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(mean) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = mean(.data$pred)) %>% dplyr::pull(.data$predicted)

  }


  if(confint){
    if(type %in% c('states','all')){
      stop("Confidence interval prediction only available for vector predictions (not 'states' or 'all')")
    }
    # round13i B1: every interval type but the percentile is centred on the
    # original fit's prediction.
    theta_ci <- if (ci_type != 'percentile') {
      stats::predict(object, newdata = newdata, type = type, pred = 'original',
                     quantile = quantile)
    }

    if(type == 'predicted'){
      ci <- evinf_ci_by_id(prediction_boot, "pred", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(predicted=predicted),ci))
    }

    if(type == 'counts'){
      ci <- evinf_ci_by_id(cnts_boot, "count", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(count=cnts$count),ci))

    }
    if(type == 'zi'){
      ci <- evinf_ci_by_id(prbs_boot, "pr_zc", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(pr_zc=prbs$pr_zc),ci))
    }

    if(type == 'count_state'){
      ci <- evinf_ci_by_id(prbs_boot, "pr_count", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(pr_count=prbs$pr_count),ci))
    }
    if(type == 'quantile'){
      warning('Confidence interval prediction with Quantiles may yield unstable results')
      ci <- evinf_ci_by_id(q_boot, "q", conf_level, ci_type, theta_ci)
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(!!q_name:=q),ci))
    }

  }else{
    if(type == "predicted"){
      return(predicted)
    }
    if(type == "counts"){
      return(cnts$count)
    }
    if(type == "zi"){
      return(prbs$pr_zc)
    }
    if(type == "count_state"){
      return(prbs$pr_count)
    }
    if(type == 'states'){
      return(prbs)
    }
    if(type == 'quantile'){
      return(q)
    }
    if(type == 'all'){
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(predicted = predicted,
                                             !!q_name := q,
                                             prbs,cnts)))
    }
  }

}

#' Prediction for nbboot
#'
#' @param object a fitted nbboot object
#' @param newdata Data to make predictions on
#' @param type What prediction should be computed?
#' @param pred Prediction type, 'original', 'bootstrap_median', or 'bootstrap_mean'
#' @param quantile Quantile for quantile prediction
#' @param confint Should confidence intervals be created?
#' @param conf_level Confidence level when predicting with CIs
#' @param ci_type The bootstrap interval: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}}. All but the percentile are centred on the original fit's prediction.
#' @param ... Not used
#'
#' @importFrom rlang :=
#'
#' @return Predictions from nbboot
#' @export
predict.nbboot <- function(object,newdata=NULL, type = c('predicted','all', 'quantile'), pred = c('original','bootstrap_median','bootstrap_mean'),quantile=NULL,confint=FALSE, conf_level=0.9,ci_type = c('percentile','basic','normal','bc'),...){
  
  pred <- match.arg(pred, c('original','bootstrap_median','bootstrap_mean'))
  ci_type <- match.arg(ci_type)
  
  type <- match.arg(type,c('predicted','all', 'quantile'))

  newdata <- evinf_competitor_newdata(object, newdata)  # round13e C1
  
  if(type %in% c('states','all') & confint){
    stop('Confidence interval prediction only available for vector outputs')
  }
  
  if(pred %in% c('bootstrap_median','bootstrap_mean') | confint){
    object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))    
    nboots <- length(object$bootstraps)
    if(is.null(newdata)){
      newdata <- object$full_run$model
    }
  
    
    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q_boot <- purrr::map(object$bootstraps, function(b)
          tibble::tibble(q = quantiles_from_nb(quantile, b, newdata = newdata),
                         id = 1:nrow(newdata)))
      }else{
        q_boot <- NULL
      }
    }else{
      q_boot <- NULL
    }

    prediction_boot <- purrr::map(object$bootstraps, function(b)
      tibble::tibble(pred = predict(b, type = 'r', newdata = newdata),
                     id = 1:nrow(newdata)))
    
  }
  
  
  if(pred == 'original'){
    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q <- quantiles_from_nb(quantile,object$full_run,newdata = newdata)
      }else{
        q <- NULL
      }
    }
  
    ## Estimate mu_nb for all individuals

    predicted <- if(is.null(newdata)){
      predict(object$full_run, type = 'r')
    }else{
      predict(object$full_run, type = 'r', newdata = newdata)
    }

  }else if(pred=='bootstrap_median'){

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(median) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = median(.data$pred)) %>% dplyr::pull(.data$predicted)
    
  }else if(pred=='bootstrap_mean'){
    warning('Bootstrapped mean predictions are experimental and may yield infinite values')
  
    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(mean) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = mean(.data$pred)) %>% dplyr::pull(.data$predicted)
    
  }
  
  
  if(confint){
    if(type %in% c('states','all')){
      stop("Confidence interval prediction only available for vector predictions (not 'states' or 'all')")
    }
    # round13i B1: every interval type but the percentile is centred on the
    # original fit's prediction.
    theta_ci <- if (ci_type != 'percentile') {
      stats::predict(object, newdata = newdata, type = type, pred = 'original',
                     quantile = quantile)
    }
    
    if(type == 'predicted'){
      ci <- evinf_ci_by_id(prediction_boot, "pred", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(predicted=predicted),ci))
    }
    if(type == 'quantile'){
      warning('Confidence interval prediction with Quantiles may yield unstable results')
      ci <- evinf_ci_by_id(q_boot, "q", conf_level, ci_type, theta_ci)
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(!!q_name:=q),ci))
    }
    
  }else{
    if(type == "predicted"){
      return(predicted)
    }
    if(type == 'quantile'){
      return(q)
    }
    if(type == 'all'){
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(predicted = predicted,
                                             !!q_name := q)))
    }
  }

}

#' Prediction for poissonboot
#'
#' @param object a fitted poissonboot object
#' @param newdata Data to make predictions on
#' @param type What prediction should be computed?
#' @param pred Prediction type, 'original', 'bootstrap_median', or 'bootstrap_mean'
#' @param quantile Quantile for quantile prediction
#' @param confint Should confidence intervals be created?
#' @param conf_level Confidence level when predicting with CIs
#' @param ci_type The bootstrap interval: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}}. All but the percentile are centred on the original fit's prediction.
#' @param ... Not used
#'
#' @importFrom rlang :=
#'
#' @return Predictions from poissonboot
#' @export
predict.poissonboot <- function(object,newdata=NULL, type = c('predicted','all', 'quantile'), pred = c('original','bootstrap_median','bootstrap_mean'),quantile=NULL,confint=FALSE, conf_level=0.9,ci_type = c('percentile','basic','normal','bc'),...){

  pred <- match.arg(pred, c('original','bootstrap_median','bootstrap_mean'))
  ci_type <- match.arg(ci_type)

  type <- match.arg(type,c('predicted','all', 'quantile'))

  newdata <- evinf_competitor_newdata(object, newdata)  # round13e C1

  if(type %in% c('states','all') & confint){
    stop('Confidence interval prediction only available for vector outputs')
  }

  if(pred %in% c('bootstrap_median','bootstrap_mean') | confint){
    object$bootstraps <- object$bootstraps %>% purrr::discard(~'try-error' %in% class(.x))
    nboots <- length(object$bootstraps)
    if(is.null(newdata)){
      newdata <- object$full_run$model
    }


    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q_boot <- purrr::map(object$bootstraps, function(b)
          tibble::tibble(q = quantiles_from_poisson(quantile, b, newdata = newdata),
                         id = 1:nrow(newdata)))
      }else{
        q_boot <- NULL
      }
    }else{
      q_boot <- NULL
    }

    prediction_boot <- purrr::map(object$bootstraps, function(b)
      tibble::tibble(pred = predict(b, type = 'r', newdata = newdata),
                     id = 1:nrow(newdata)))

  }


  if(pred == 'original'){
    if(type %in% c('quantile','all')){
      if(type == 'quantile' & is.null(quantile)){
        stop('quantile must be provided for quantile prediction')
      }else if(!is.null(quantile)){
        q <- quantiles_from_poisson(quantile,object$full_run,newdata = newdata)
      }else{
        q <- NULL
      }
    }

    ## Estimate mu_nb for all individuals

    predicted <- if(is.null(newdata)){
      predict(object$full_run, type = 'r')
    }else{
      predict(object$full_run, type = 'r', newdata = newdata)
    }

  }else if(pred=='bootstrap_median'){

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(median) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }

    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = median(.data$pred)) %>% dplyr::pull(.data$predicted)

  }else if(pred=='bootstrap_mean'){
    warning('Bootstrapped mean predictions are experimental and may yield infinite values')

    if(!is.null(q_boot)){
      q <- q_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>%
        dplyr::summarize_all(mean) %>% dplyr::select(-"id") %>% dplyr::pull(.data$q)
    }else{
      q <- NULL
    }
    predicted <- prediction_boot %>% dplyr::bind_rows() %>% dplyr::group_by(.data$id) %>% dplyr::summarize(predicted = mean(.data$pred)) %>% dplyr::pull(.data$predicted)

  }


  if(confint){
    if(type %in% c('states','all')){
      stop("Confidence interval prediction only available for vector predictions (not 'states' or 'all')")
    }
    # round13i B1: every interval type but the percentile is centred on the
    # original fit's prediction.
    theta_ci <- if (ci_type != 'percentile') {
      stats::predict(object, newdata = newdata, type = type, pred = 'original',
                     quantile = quantile)
    }

    if(type == 'predicted'){
      ci <- evinf_ci_by_id(prediction_boot, "pred", conf_level, ci_type, theta_ci)
      return(dplyr::bind_cols(tibble::tibble(predicted=predicted),ci))
    }
    if(type == 'quantile'){
      warning('Confidence interval prediction with Quantiles may yield unstable results')
      ci <- evinf_ci_by_id(q_boot, "q", conf_level, ci_type, theta_ci)
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(!!q_name:=q),ci))
    }

  }else{
    if(type == "predicted"){
      return(predicted)
    }
    if(type == 'quantile'){
      return(q)
    }
    if(type == 'all'){
      q_name <- paste0('q',100*quantile)
      return(dplyr::bind_cols(tibble::tibble(predicted = predicted,
                                             !!q_name := q)))
    }
  }

}
