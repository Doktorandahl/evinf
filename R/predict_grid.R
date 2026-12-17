# audit 4.6 - prediction grids for effect displays.

# Held-fixed value for a covariate: mean/median for numerics, modal level for
# factors/characters/logicals.
evinf_hold_fixed <- function(x, fixed) {
  if (is.numeric(x)) {
    return(if (fixed == "median") stats::median(x, na.rm = TRUE)
           else mean(x, na.rm = TRUE))
  }
  tab <- sort(table(x), decreasing = TRUE)
  lev <- names(tab)[1]
  if (is.factor(x)) factor(lev, levels = levels(x)) else methods::as(lev, class(x)[1])
}

#' Build a prediction grid and evaluate a model over it
#'
#' Varies one covariate over a range (or set of values) while holding the others
#' at representative values, and returns the model predictions in long form -
#' the raw material for an effect plot.
#'
#' @param object A fitted \code{evzinb} / \code{evinb} model.
#' @param variable Name of the covariate to vary.
#' @param values Optional explicit values for \code{variable}; otherwise an
#'   evenly spaced sequence (numeric) or all levels (factor).
#' @param n Number of grid points for a numeric \code{variable}.
#' @param at Named list of values at which to hold specific other covariates.
#' @param fixed How to hold the remaining numeric covariates: \code{"mean"} or
#'   \code{"median"}.
#' @param type Prediction type: \code{"states"}, \code{"harmonic"},
#'   \code{"explog"}, \code{"quantile"}, \code{"counts"} or \code{"pareto_alpha"}.
#' @param quantile Quantile for \code{type = "quantile"}.
#' @param confint Add bootstrap confidence intervals (not for \code{"states"}).
#' @param conf_level Confidence level.
#' @param ci_type The bootstrap interval: \code{"percentile"} (the default), \code{"basic"}, \code{"normal"} or \code{"bc"}; see \code{\link{confint.evzinb}}.
#' @param clamp_alpha_pl (round11 A4) \code{type = "explog"} only; forwarded to
#'   \code{predict()}. See \code{?predict.evzinb}.
#'
#' @return A tibble with columns \code{variable}, \code{value}, \code{type},
#'   \code{estimate}, \code{conf.low}, \code{conf.high} (the last two \code{NA}
#'   when \code{confint = FALSE}).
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
#' predict_grid(model, "x1", type = "harmonic")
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
#' predict_grid(hks_mod, "troopLag", type = "states")
#' }
predict_grid <- function(object, variable, values = NULL, n = 50, at = list(),
                         fixed = c("mean", "median"),
                         type = c("states", "harmonic", "explog", "quantile",
                                  "counts", "pareto_alpha"),
                         quantile = NULL, confint = FALSE, conf_level = 0.9,
                         clamp_alpha_pl = FALSE,
                         ci_type = c("percentile", "basic", "normal", "bc")) {
  evinf_require_pareto(object, "predict_grid()")  # round14: until round 15
  ci_type <- match.arg(ci_type)
  fixed <- match.arg(fixed)
  type <- match.arg(type)
  if (!inherits(object, c("evzinb", "evinb"))) {
    stop("`object` must be a fitted evzinb / evinb model.", call. = FALSE)
  }
  dat <- object$data$data
  raw_vars <- evinf_raw_vars(object)  # round13d D1
  if (!variable %in% raw_vars) {
    stop("`variable` must be one of: ", paste(raw_vars, collapse = ", "), ".",
         call. = FALSE)
  }

  if (is.null(values)) {
    col <- dat[[variable]]
    values <- if (is.numeric(col)) {
      seq(min(col, na.rm = TRUE), max(col, na.rm = TRUE), length.out = n)
    } else if (is.factor(col)) {
      factor(levels(col), levels = levels(col))
    } else {
      sort(unique(col))
    }
  }

  grid <- tibble::tibble(!!variable := values)
  for (v in setdiff(raw_vars, variable)) {
    grid[[v]] <- if (v %in% names(at)) at[[v]] else
      evinf_hold_fixed(dat[[v]], fixed)
  }

  if (type == "states") {
    if (confint) {
      message("predict_grid(): confidence intervals are not available for ",
              "type = \"states\".")
    }
    st <- stats::predict(object, newdata = grid, type = "states")
    keep <- c("pr_zero", "pr_count", "pr_evi")
    keep <- intersect(keep, names(st))
    long <- tidyr::pivot_longer(
      dplyr::bind_cols(tibble::tibble(value = values), st[, keep, drop = FALSE]),
      cols = dplyr::all_of(keep), names_to = "type", values_to = "estimate"
    )
    return(tibble::tibble(
      variable = variable, value = long$value, type = long$type,
      estimate = long$estimate, conf.low = NA_real_, conf.high = NA_real_
    ))
  }

  args <- list(object, newdata = grid, type = type)
  if (type == "quantile") {
    if (is.null(quantile)) {
      stop("`quantile` is required for type = \"quantile\".", call. = FALSE)
    }
    args$quantile <- quantile
  }
  if (type == "explog") {
    args$clamp_alpha_pl <- clamp_alpha_pl
  }
  if (confint) {
    args$confint <- TRUE
    args$conf_level <- conf_level
    # round13i B1: only when not the default, so the call is as before.
    if (ci_type != "percentile") {
      args$ci_type <- ci_type
    }
  }
  pred <- do.call(stats::predict, args)

  if (confint) {
    est_col <- setdiff(names(pred), c("ci_lb", "ci_ub"))[1]
    out <- tibble::tibble(
      variable = variable, value = values, type = type,
      estimate = pred[[est_col]], conf.low = pred$ci_lb, conf.high = pred$ci_ub
    )
  } else {
    out <- tibble::tibble(
      variable = variable, value = values, type = type,
      estimate = as.numeric(pred), conf.low = NA_real_, conf.high = NA_real_
    )
  }
  out
}
