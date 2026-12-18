# round10 H.2-H.6 (audit sec5.8, dev/claude_code_round10_prompt.md): forecasting
# helpers built on evinf_pmf()/evinf_cdf() (R/evinf_pmf.R). New dedicated
# functions rather than extensions of evinf_predict_engine() (R/predict_evzinb.R)
# -- that engine is shared by every existing type and is the highest-risk file
# to touch; predict.evzinb()/predict.evinb() dispatch to these first and fall
# through to the untouched engine otherwise. This also satisfies H.3's own
# backward-compat requirement directly: a length-1 `quantile` never reaches
# this file at all, so it is unconditionally identical to today.
#
# Every function below takes an explicit `evzinb` boolean from the caller's
# own S3 dispatch (predict.evzinb()/predict.evinb() hardcode TRUE/FALSE, the
# same pattern evinf_predict_per_boot()/predict_from_boot() already use) and
# threads it through as `is_zinb` to evinf_dist_params()/evinf_pmf()/
# evinf_cdf() -- never inherits() -- since a bootstrap replicate does not
# reliably carry the "evzinb"/"evinb" class (see R/evinf_pmf.R).

.evinf_predict_types_evzinb <- c(
  'harmonic', 'explog', 'counts', 'pareto_alpha', 'zi', 'evinf',
  'count_state', 'states', 'all', 'quantile',
  'distribution', 'exceedance', 'draws', 'ev_params'
)
.evinf_predict_types_evinb <- c(
  'harmonic', 'explog', 'counts', 'pareto_alpha', 'evinf',
  'count_state', 'states', 'all', 'quantile',
  'distribution', 'exceedance', 'draws', 'ev_params'
)

# round11 A5: which of predict()'s type-specific formals are meaningful for
# each `type`. Every one of these is already a named formal on
# predict.evzinb()/predict.evinb(), so a *correctly spelled* one never falls
# into `...` regardless of `type` -- this table is what lets a call that
# supplies one for the wrong type be caught anyway (e.g. `threshold` with
# `type = "harmonic"`), which is the milder form of the same failure that let
# A4's clamp_alpha_pl look implemented when it silently wasn't.
.evinf_predict_type_args <- list(
  harmonic     = character(0),
  explog       = "clamp_alpha_pl",
  counts       = character(0),
  pareto_alpha = character(0),
  zi           = character(0),
  evinf        = character(0),
  count_state  = character(0),
  states       = character(0),
  all          = c("quantile", "clamp_alpha_pl"),
  quantile     = c("quantile", "keep"),
  distribution = c("support", "max_support", "format", "keep"),
  exceedance   = c("threshold", "keep"),
  draws        = c("n_draws", "parameter_uncertainty", "seed", "keep"),
  ev_params    = "keep"
)

.evinf_predict_universal_args <- c(
  "pred", "confint", "conf_level", "ci_type", "multicore", "ncores",
  "return_bootstraps", "exclude_degenerate"
)

# Validate predict.evzinb()/predict.evinb()'s `...` and type-specific
# arguments for `type` (round11 A5). `dots` is `list(...)`: any name in it is
# not a known predict() argument at all (a typo), and errors, naming the
# valid arguments for this `type`. `supplied` is a named logical vector, one
# entry per type-specific formal, TRUE where the *caller* actually passed
# that argument -- collected by predict.evzinb()/predict.evinb() themselves
# via missing(), since missing() only works in the frame that declares the
# formal. A supplied argument that is valid but irrelevant for `type` warns
# instead of erroring (silently ignoring it is the failure being guarded
# against, but it is not itself a mistyped call).
evinf_validate_predict_args <- function(type, dots, supplied) {
  if (length(dots)) {
    valid <- c(.evinf_predict_universal_args, .evinf_predict_type_args[[type]])
    stop(
      "predict(): unknown argument", if (length(dots) > 1L) "s " else " ",
      paste(sQuote(names(dots)), collapse = ", "), " for type = ",
      sQuote(type), ". Valid arguments (beyond object/newdata/type) are: ",
      paste(sQuote(valid), collapse = ", "), ".",
      call. = FALSE
    )
  }
  relevant <- .evinf_predict_type_args[[type]] %||% character(0)
  irrelevant <- setdiff(names(supplied)[supplied], relevant)
  if (length(irrelevant)) {
    warning(
      "predict(): argument", if (length(irrelevant) > 1L) "s " else " ",
      paste(sQuote(irrelevant), collapse = ", "),
      if (length(irrelevant) > 1L) " are ignored" else " is ignored",
      " for type = ", sQuote(type), ".",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Shared entry point for predict.evzinb()/predict.evinb(): the three new
# H.2/H.4/H.5 types, and type = "quantile" with length(quantile) > 1 (H.3),
# are handled by the dedicated functions in this file; every other type
# (including a length-1 or NULL `quantile`) falls through to the untouched
# evinf_predict_engine() (R/predict_evzinb.R), so existing behavior for
# every pre-round10 type is exactly what it was before this file existed.
evinf_predict_dispatch <- function(object, newdata, type, pred, quantile,
                                   confint, conf_level, multicore, ncores,
                                   return_bootstraps, exclude_degenerate,
                                   support, max_support, format, threshold,
                                   n_draws, parameter_uncertainty, seed, keep,
                                   evzinb, clamp_alpha_pl = FALSE,
                                   ci_type = "percentile") {
  choices <- if (evzinb) .evinf_predict_types_evzinb else .evinf_predict_types_evinb
  type <- normalize_predict_type(type, choices)

  if (identical(type, 'quantile') && !is.null(quantile) && length(quantile) > 1L) {
    return(evinf_predict_quantile_vec(
      object, newdata = newdata, quantile = quantile, confint = confint,
      conf_level = conf_level, multicore = multicore, ncores = ncores,
      return_bootstraps = return_bootstraps, exclude_degenerate = exclude_degenerate,
      keep = keep, evzinb = evzinb, ci_type = ci_type
    ))
  }
  if (identical(type, 'distribution')) {
    if (isTRUE(confint)) {
      stop(
        "Confidence interval prediction is not available for type = ",
        "'distribution' (the full predictive distribution is already the ",
        "quantity a CI would summarize; use type = 'quantile' or ",
        "'exceedance' with confint = TRUE instead).", call. = FALSE
      )
    }
    return(evinf_predict_distribution(
      object, newdata = newdata, support = support, max_support = max_support,
      format = format, keep = keep, evzinb = evzinb
    ))
  }
  if (identical(type, 'exceedance')) {
    return(evinf_predict_exceedance(
      object, newdata = newdata, threshold = threshold, confint = confint,
      conf_level = conf_level, multicore = multicore, ncores = ncores,
      return_bootstraps = return_bootstraps, exclude_degenerate = exclude_degenerate,
      keep = keep, evzinb = evzinb, ci_type = ci_type
    ))
  }
  if (identical(type, 'ev_params')) {
    return(evinf_predict_ev_params(
      object, newdata = newdata, confint = confint, conf_level = conf_level,
      multicore = multicore, ncores = ncores,
      return_bootstraps = return_bootstraps, exclude_degenerate = exclude_degenerate,
      keep = keep, evzinb = evzinb, ci_type = ci_type
    ))
  }
  if (identical(type, 'draws')) {
    return(evinf_predict_draws(
      object, newdata = newdata, n_draws = n_draws,
      parameter_uncertainty = parameter_uncertainty, seed = seed, keep = keep,
      evzinb = evzinb
    ))
  }

  evinf_predict_engine(
    object, newdata = newdata, type = type, pred = pred, quantile = quantile,
    confint = confint, conf_level = conf_level, multicore = multicore,
    ncores = ncores, return_bootstraps = return_bootstraps,
    exclude_degenerate = exclude_degenerate, evzinb = evzinb,
    clamp_alpha_pl = clamp_alpha_pl, ci_type = ci_type
  )
}

# round10 H.6: carry identifier columns from newdata into a result, for a
# join key on panel data rather than row-order matching. `idx` maps each
# output row to its newdata row (defaults to 1:1 for one-row-per-observation
# results; a long result with several rows per observation, e.g. H.2's
# distribution or H.5's draws, passes the repeated index it already built).
evinf_bind_keep <- function(out, newdata, keep, idx = NULL) {
  if (is.null(keep)) {
    return(out)
  }
  missing_cols <- setdiff(keep, names(newdata))
  if (length(missing_cols) > 0L) {
    stop(
      "`keep` column", if (length(missing_cols) > 1L) "s " else " ",
      "not found in newdata: ", paste(sQuote(missing_cols), collapse = ", "),
      call. = FALSE
    )
  }
  if (is.null(idx)) {
    idx <- seq_len(nrow(out))
  }
  dplyr::bind_cols(tibble::as_tibble(newdata)[idx, keep, drop = FALSE], out)
}

#' The full predictive distribution: a long tibble or an n x K matrix
#' (round10 H.2)
#'
#' @param support Optional shared support (a vector of y values) for every
#'   row. Defaults to \code{0:K}, \code{K} the ceiling of the 0.999 mixture
#'   quantile across all rows (so the heaviest-tailed row sets the support
#'   for every row), capped at \code{max_support} (a message names the cap
#'   when it bites).
#' @param max_support Upper bound on the default support's \code{K} (default
#'   1e5); ignored when \code{support} is supplied explicitly.
#' @param format \code{"long"} (default; a tibble with \code{.row}, \code{y},
#'   \code{prob}) or \code{"matrix"} (the raw \eqn{n \times K} matrix
#'   \code{evinf_pmf()} returns, columns named by \code{support}).
#' @param keep Optional character vector of \code{newdata} column names to
#'   carry into the \code{"long"} result (round10 H.6); ignored (with a
#'   message) for \code{format = "matrix"}, which has nowhere to put them.
#' @noRd
evinf_predict_distribution <- function(object, newdata, support = NULL,
                                       max_support = 1e5,
                                       format = c("long", "matrix"),
                                       keep = NULL, evzinb) {
  format <- match.arg(format)
  if (is.null(newdata)) {
    newdata <- object$data$data
  }
  n <- nrow(newdata)

  if (is.null(support)) {
    p <- evinf_dist_params(object, newdata = newdata, is_zinb = evzinb)
    q999 <- mixture_quantile(
      0.999, p$pl_alpha, p$C, p$nb_mu, p$nb_alpha, p$probabilities,
      family_count = p$family$count, family_zero = p$family$zero, kappa = p$kappa
    )
    K <- max(q999[is.finite(q999)])
    if (K > max_support) {
      message(
        "evinf (predict distribution): the default support's upper bound (",
        K, ", the 0.999 mixture quantile of the heaviest-tailed row) ",
        "exceeds max_support (", max_support, "); truncating there. Pass ",
        "`support = ` explicitly for a wider (or narrower) support."
      )
      K <- max_support
    }
    support <- 0:K
  }

  pmf <- evinf_pmf(object, newdata = newdata, support = support, is_zinb = evzinb)

  if (format == "matrix") {
    if (!is.null(keep)) {
      message("evinf (predict distribution): `keep` is ignored for format = \"matrix\".")
    }
    dimnames(pmf) <- list(NULL, as.character(support))
    return(pmf)
  }

  idx <- rep(seq_len(n), each = length(support))
  out <- tibble::tibble(
    .row = idx,
    y = rep(support, times = n),
    prob = as.vector(t(pmf))
  )
  evinf_bind_keep(out, newdata, keep, idx = idx)
}

# Shared bootstrap-CI machinery for the "vector of scalar predictions per
# row" shape (H.3's several quantiles, H.4's several thresholds): `fn(dp)`
# computes an n x length(cols) matrix (or a length-n vector for a single
# column) of point estimates from one evinf_dist_params() result; this runs
# it once on `object` for the point estimate and, if `confint`, once per
# usable bootstrap replicate for the interval.
# round15 E4: `params` builds fn's argument from a fit (evinf_dist_params(),
# or evinf_ev_params() for type = "ev_params").
evinf_boot_ci_matrix <- function(object, newdata, fn, col_names, confint,
                                 conf_level, multicore, ncores,
                                 return_bootstraps, exclude_degenerate, evzinb,
                                 ci_type = "percentile",
                                 params = evinf_dist_params) {
  p <- params(object, newdata = newdata, is_zinb = evzinb)
  est <- fn(p)
  if (!is.matrix(est)) {
    est <- matrix(est, ncol = 1)
  }
  colnames(est) <- col_names
  out <- tibble::as_tibble(est)

  if (!confint) {
    return(list(out = out, bootstraps = NULL))
  }

  boots <- evinf_usable_bootstraps(object, exclude_degenerate)
  if (length(boots) == 0L) {
    stop("No usable bootstrap replicates for a confidence interval.", call. = FALSE)
  }
  per_boot <- evinf_with_plan(multicore, ncores, {
    evinf_pmap(
      boots,
      evinf_boot_ci_one,
      newdata = newdata, fn = fn, col_names = col_names, evzinb = evzinb,
      params = params,
      seed = object$boot_seeds[[1]] %||% 1L, label = "predict bootstrap"
    )
  })

  qs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
  for (j in seq_along(col_names)) {
    col_boot <- vapply(per_boot, function(m) m[, j], numeric(nrow(newdata)))
    if (identical(ci_type, "percentile")) {
      out[[paste0(col_names[j], "_lo")]] <- apply(col_boot, 1, stats::quantile, probs = qs[1])
      out[[paste0(col_names[j], "_hi")]] <- apply(col_boot, 1, stats::quantile, probs = qs[2])
    } else {
      # round13i B1: the row's draws about its original-fit estimate.
      ci <- evinf_boot_interval(est[, j], t(col_boot), conf_level, ci_type)
      out[[paste0(col_names[j], "_lo")]] <- unname(ci[, 1])
      out[[paste0(col_names[j], "_hi")]] <- unname(ci[, 2])
    }
  }
  list(out = out, bootstraps = if (return_bootstraps) per_boot else NULL)
}

# One bootstrap replicate's n x length(col_names) matrix for
# evinf_boot_ci_matrix(), as mapped by evinf_pmap() (round13b B2): top level
# so the mapped function encloses nothing but the evinf namespace. `fn`
# arrives through `...`, so it must not enclose large objects either -- see
# evinf_quantile_fn() / evinf_exceedance_fn().
evinf_boot_ci_one <- function(b, newdata, fn, col_names, evzinb,
                              params = evinf_dist_params) {
  pb <- params(b, newdata = newdata, is_zinb = evzinb)
  eb <- fn(pb)
  if (!is.matrix(eb)) {
    eb <- matrix(eb, ncol = 1)
  }
  colnames(eb) <- col_names
  eb
}

# The per-row quantity functions evinf_boot_ci_matrix() takes as `fn`, built
# by top-level factories (round13b B2): `fn` is passed to the workers through
# `...`, and furrr serialises it with its environment. Defined inline in
# evinf_predict_quantile_vec() / evinf_predict_exceedance() it enclosed their
# frame, and so the fitted `object` with every bootstrap replicate (~45 MB at
# 1000 bootstraps, per chunk). Each environment here holds only the
# quantile / threshold vector.
evinf_quantile_fn <- function(quantile) {
  force(quantile)
  function(dp) {
    mixture_quantile(quantile, dp$pl_alpha, dp$C, dp$nb_mu, dp$nb_alpha,
                     dp$probabilities, family_count = dp$family$count,
                     family_zero = dp$family$zero, kappa = dp$kappa)
  }
}

evinf_exceedance_fn <- function(threshold) {
  force(threshold)
  function(dp) {
    vapply(threshold, evinf_exceedance_one, numeric(length(dp$nb_mu)), dp = dp)
  }
}

#' Several mixture quantiles at once, with optional bootstrap CI (round10 H.3)
#' @noRd
evinf_predict_quantile_vec <- function(object, newdata, quantile, confint,
                                       conf_level, multicore, ncores,
                                       return_bootstraps, exclude_degenerate,
                                       keep, evzinb, ci_type = "percentile") {
  if (is.null(newdata)) {
    newdata <- object$data$data
  }
  col_names <- paste0("q", 100 * quantile)
  fn <- evinf_quantile_fn(quantile)
  res <- evinf_boot_ci_matrix(
    object, newdata, fn, col_names, confint, conf_level, multicore, ncores,
    return_bootstraps, exclude_degenerate, evzinb, ci_type
  )
  out <- evinf_bind_keep(res$out, newdata, keep)
  if (return_bootstraps) list(ci = out, bootstraps = res$bootstraps) else out
}

# P(Y >= k) = 1 - F(k - 1); mixture_p()/evinf_cdf() were never designed for
# x = -1, so threshold = 0 ("P(Y >= 0)", which is 1 for every count-valued
# model here) is handled directly instead of evaluated at k - 1 = -1.
evinf_exceedance_one <- function(k, dp) {
  if (k <= 0) {
    return(rep(1, length(dp$nb_mu)))
  }
  Fkm1 <- mixture_p(k - 1, dp$pl_alpha, dp$C, dp$nb_mu, dp$nb_alpha,
                    dp$probabilities, family_count = dp$family$count,
                    family_zero = dp$family$zero, kappa = dp$kappa)
  1 - Fkm1
}

#' Exceedance probabilities P(Y >= threshold), with optional bootstrap CI
#' (round10 H.4)
#' @noRd
evinf_predict_exceedance <- function(object, newdata, threshold, confint,
                                     conf_level, multicore, ncores,
                                     return_bootstraps, exclude_degenerate,
                                     keep, evzinb, ci_type = "percentile") {
  if (is.null(newdata)) {
    newdata <- object$data$data
  }
  if (is.null(threshold)) {
    stop("`threshold` must be provided for exceedance prediction.", call. = FALSE)
  }
  col_names <- paste0("p_ge_", threshold)
  fn <- evinf_exceedance_fn(threshold)
  res <- evinf_boot_ci_matrix(
    object, newdata, fn, col_names, confint, conf_level, multicore, ncores,
    return_bootstraps, exclude_degenerate, evzinb, ci_type
  )
  out <- evinf_bind_keep(res$out, newdata, keep)
  if (return_bootstraps) list(ci = out, bootstraps = res$bootstraps) else out
}

#' Predictive draws, long tibble (round10 H.5)
#'
#' Shares the sampler with \code{\link{simulate.evzinb}}/
#' \code{\link{simulate.evinb}} -- \code{revzinb_fit()}/\code{revinb_fit()}
#' (R/predict_evzinb.R) -- rather than a second one.
#'
#' @param parameter_uncertainty If \code{TRUE}, each draw uses a randomly
#'   chosen usable bootstrap replicate's parameters instead of the
#'   full-sample estimate.
#' @noRd
evinf_predict_draws <- function(object, newdata, n_draws, parameter_uncertainty,
                                seed, keep, evzinb) {
  if (is.null(newdata)) {
    newdata <- object$data$data
  }
  n <- nrow(newdata)
  draw_fn <- if (evzinb) revzinb_fit else revinb_fit

  rng_state <- evinf_pre_draw_rng_state(seed)

  if (!isTRUE(parameter_uncertainty)) {
    draws <- evinf_with_seed(seed, draw_fn(object, newdata = newdata, n_draws = n_draws))
    if (n_draws == 1L) {
      draws <- list(draws)
    }
  } else {
    boots <- evinf_usable_bootstraps(object, exclude_degenerate = TRUE)
    if (length(boots) == 0L) {
      stop("No usable bootstrap replicates for parameter_uncertainty = TRUE.",
          call. = FALSE)
    }
    draws <- evinf_with_seed(seed, {
      boot_idx <- sample.int(length(boots), n_draws, replace = TRUE)
      lapply(boot_idx, function(i) draw_fn(boots[[i]], newdata = newdata, n_draws = 1))
    })
  }

  idx <- rep(seq_len(n), times = n_draws)
  out <- tibble::tibble(
    .row = idx,
    .draw = rep(seq_len(n_draws), each = n),
    y = unlist(draws, use.names = FALSE)
  )
  out <- evinf_bind_keep(out, newdata, keep, idx = idx)
  attr(out, "seed") <- rng_state
  out
}

# round15 E4 (D8): the EV state's parameters per row -- the tail index
# alpha (unclamped, as fitted), the GPD scale kappa (C_EV for ev =
# "pareto"), kappa / C_EV, and the EVT shape xi = 1 / alpha and scale
# sigma = kappa / alpha of the exceedances Y - C_EV. summary()'s derived
# block (round15 F4) uses the same function.
evinf_ev_params <- function(object, newdata = NULL, is_zinb = NULL) {
  alpha <- fitted_alpha_from_evzinb(object, newdata = newdata)$pareto_alpha
  kappa <- fitted_kappa_from_evzinb(object, newdata = newdata) %||%
    rep(object$coef$C, length(alpha))
  cbind(alpha = alpha, kappa = kappa, kappa_ratio = kappa / object$coef$C,
        xi = 1 / alpha, sigma = kappa / alpha)
}

evinf_ev_params_fn <- function(dp) dp

#' The EV state's parameters per row, with optional bootstrap CI (round15 E4)
#' @noRd
evinf_predict_ev_params <- function(object, newdata, confint, conf_level,
                                    multicore, ncores, return_bootstraps,
                                    exclude_degenerate, keep, evzinb,
                                    ci_type = "percentile") {
  if (is.null(newdata)) {
    newdata <- object$data$data
  }
  res <- evinf_boot_ci_matrix(
    object, newdata, evinf_ev_params_fn,
    c("alpha", "kappa", "kappa_ratio", "xi", "sigma"), confint, conf_level,
    multicore, ncores, return_bootstraps, exclude_degenerate, evzinb, ci_type,
    params = evinf_ev_params
  )
  out <- evinf_bind_keep(res$out, newdata, keep)
  # round15b B1 (D20): a gpd fit with many replicates at a scale bound.
  if (isTRUE(confint) && evinf_is_gpd(object)) {
    evinf_bound_message(object, exclude_degenerate)
  }
  if (return_bootstraps) list(ci = out, bootstraps = res$bootstraps) else out
}
