# audit 4.7 - paired-bootstrap fit comparison for evzinbcomp objects.

# Per-bootstrap fit statistics for the evinf model (constant npar, so AIC/BIC are
# recomputed from the trace log-likelihood rather than trusting a bootstrap
# object's own AIC, which for evinb still counts the fixed ZI coefficients).
# audit0.10 §1.6: excluded replicates are set to NULL, not dropped, so the
# position still lines up with the compared models' bootstrap lists.
evinf_boot_fit_stats <- function(comp, exclude_degenerate = TRUE) {
  ev <- comp$model
  npar <- length(ev$par.all)
  nobs <- nrow(ev$data$x.nb)
  lapply(ev$bootstraps, function(b) {
    if (inherits(b, "try-error") ||
        (isTRUE(exclude_degenerate) && isTRUE(b$degenerate))) {
      return(NULL)
    }
    ll <- b$log.lik
    c(logLik = ll, npar = npar,
      AIC = 2 * npar - 2 * ll, BIC = log(nobs) * npar - 2 * ll,
      rmse = NA_real_, rmsle = NA_real_)
  })
}

# Per-bootstrap fit statistics for a compared nbboot / zinbboot slot.
compared_boot_fit_stats <- function(slot) {
  lapply(slot$bootstraps, function(b) {
    if (inherits(b, "try-error") || is.null(b$fit_stats)) {
      return(NULL)
    }
    c(b$fit_stats,
      rmse = if (is.null(b$oob_rmse)) NA_real_ else b$oob_rmse,
      rmsle = if (is.null(b$oob_rmsle)) NA_real_ else b$oob_rmsle)
  })
}

#' Compare the extreme-value model against its plainer counterparts
#'
#' For each compared model (\code{nb}, \code{zinb}, and any winsorized /
#' razorized variants) and each metric, computes the paired bootstrap difference
#' \code{evinf - compared} (so a negative median favours the extreme-value
#' model, matching Table B3 of the ISQ appendix), the proportion of bootstraps
#' in which the evinf model is better, and the number of bootstrap pairs where
#' both fits succeeded.
#'
#' The \code{aic} / \code{bic} rows are \code{NA} for a \code{*_razor} or
#' \code{*_winsor} slot (round8 0.5): a razorised fit is estimated on fewer
#' observations than the evinf model, and a winsorised fit is estimated on a
#' different outcome, so their AIC/BIC are not on the same scale as the evinf
#' model's and a difference between them is not meaningful. The RMSE / RMSLE
#' rows for those slots remain comparable, because out-of-bag error is always
#' computed against the raw (un-winsorised, un-razorised) outcome.
#'
#' @param comp An \code{evzinbcomp} object from \code{\link{compare_models}()}.
#' @param metrics Which metrics: any of \code{"aic"}, \code{"bic"}, \code{"rmse"},
#'   \code{"rmsle"}. RMSE / RMSLE come from the out-of-bag predictions and need
#'   \code{\link{oob_evaluation}()} on the evinf model.
#' @param exclude_degenerate Drop bootstrap replicates of the evinf model
#'   flagged degenerate (default \code{TRUE}); see the \code{alpha_floor}
#'   argument of \code{\link{evinf_control}}. Excluded replicates are treated as
#'   missing rather than dropped, so the pairing with the compared models'
#'   replicates is preserved.
#' @param ... Unused.
#'
#' @return A tibble of class \code{evinf_compare_fit} with columns \code{model},
#'   \code{metric}, \code{median_difference}, \code{prop_evinf_better},
#'   \code{n_pairs}. \code{median_difference} / \code{prop_evinf_better} are
#'   \code{NA} for the \code{aic} / \code{bic} rows of a \code{*_razor} or
#'   \code{*_winsor} slot (see Details); \code{n_pairs} is left as computed on
#'   the returned object (\code{print()} blanks it for those rows instead,
#'   since a pair count next to an \code{NA} metric reads like a bug).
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
#' compare_fit(compare_models(model, init_theta = 0.3))
#' }
compare_fit <- function(comp, metrics = c("aic", "bic", "rmse", "rmsle"),
                        exclude_degenerate = TRUE, ...) {
  if (!inherits(comp, "evzinbcomp")) {
    stop("`comp` must be an evzinbcomp object from compare_models().", call. = FALSE)
  }
  metrics <- match.arg(metrics, c("aic", "bic", "rmse", "rmsle"), several.ok = TRUE)
  metric_key <- c(aic = "AIC", bic = "BIC", rmse = "rmse", rmsle = "rmsle")

  ev_stats <- evinf_boot_fit_stats(comp, exclude_degenerate)
  need_oob <- any(c("rmse", "rmsle") %in% metrics)
  if (need_oob) {
    ev_rmse <- suppressWarnings(oob_evaluation(comp$model, metric = "rmse",
                                               exclude_degenerate = exclude_degenerate))
    ev_rmsle <- suppressWarnings(oob_evaluation(comp$model, metric = "rmsle",
                                                exclude_degenerate = exclude_degenerate))
    for (k in seq_along(ev_stats)) {
      if (!is.null(ev_stats[[k]])) {
        ev_stats[[k]]["rmse"] <- ev_rmse[k]
        ev_stats[[k]]["rmsle"] <- ev_rmsle[k]
      }
    }
  }

  model_slots <- setdiff(names(comp), c("model", "evzinb"))
  rows <- list()
  for (slot in model_slots) {
    cmp_stats <- compared_boot_fit_stats(comp[[slot]])
    # round8 0.5 (review §6): a razorised fit is estimated on fewer
    # observations and a winsorised fit on a different outcome, so their
    # AIC/BIC are not comparable to the evinf model's even though OOB error
    # now is (§1.5) -- see compare_fit()'s Details.
    modified_data <- grepl("_razor$|_winsor$", slot)
    for (m in metrics) {
      key <- metric_key[[m]]
      # audit0.10 §1.6: evinf - compared (not compared - evinf), so a negative
      # median favours evinf -- matching the print header and plot label.
      diffs <- vapply(seq_along(ev_stats), function(k) {
        a <- ev_stats[[k]]; b <- cmp_stats[[k]]
        if (is.null(a) || is.null(b)) NA_real_ else unname(a[key] - b[key])
      }, numeric(1))
      diffs <- diffs[is.finite(diffs)]
      not_comparable <- modified_data && m %in% c("aic", "bic")
      rows[[length(rows) + 1L]] <- tibble::tibble(
        model = slot, metric = m,
        median_difference = if (not_comparable || !length(diffs)) {
          NA_real_
        } else {
          stats::median(diffs)
        },
        prop_evinf_better = if (not_comparable || !length(diffs)) {
          NA_real_
        } else {
          mean(diffs < 0)
        },
        n_pairs = length(diffs)
      )
    }
  }
  out <- dplyr::bind_rows(rows)
  class(out) <- c("evinf_compare_fit", class(out))
  out
}

#' @export
print.evinf_compare_fit <- function(x, ...) {
  cat("Paired bootstrap fit comparison (evinf - compared)\n")
  cat("  negative median favours the extreme-value model\n\n")
  df <- as.data.frame(x)
  df$median_difference <- signif(df$median_difference, 4)
  df$prop_evinf_better <- round(df$prop_evinf_better, 3)
  # round9 0.6 (review §6): n_pairs is left numeric on the object itself
  # (compare_fit()'s own docs promise it "as computed"), but showing a pair
  # count next to an NA metric reads like a bug -- blank it for display only,
  # on the same not-comparable rows the footnote below already explains.
  not_comparable <- is.na(df$median_difference) & df$metric %in% c("aic", "bic")
  n_pairs_display <- as.character(df$n_pairs)
  n_pairs_display[not_comparable] <- ""
  df$n_pairs <- n_pairs_display
  print(df, row.names = FALSE)
  # round8 0.5: flag the rows compare_fit() left NA because a razorised /
  # winsorised slot's AIC/BIC isn't comparable to the evinf model's.
  if (any(grepl("_razor$|_winsor$", df$model) & df$metric %in% c("aic", "bic"))) {
    cat("\nNote: AIC/BIC are NA for *_razor (fewer observations) and\n",
        "*_winsor (different outcome) slots -- not comparable to the\n",
        "evinf model; see ?compare_fit.\n", sep = "")
  }
  invisible(x)
}

# Long tibble of every per-bootstrap paired difference (evinf - compared).
evinf_compare_fit_long <- function(comp, metrics, exclude_degenerate = TRUE) {
  ev_stats <- evinf_boot_fit_stats(comp, exclude_degenerate)
  if (any(c("rmse", "rmsle") %in% metrics)) {
    r <- suppressWarnings(oob_evaluation(comp$model, metric = "rmse",
                                         exclude_degenerate = exclude_degenerate))
    rl <- suppressWarnings(oob_evaluation(comp$model, metric = "rmsle",
                                          exclude_degenerate = exclude_degenerate))
    for (k in seq_along(ev_stats)) if (!is.null(ev_stats[[k]])) {
      ev_stats[[k]]["rmse"] <- r[k]; ev_stats[[k]]["rmsle"] <- rl[k]
    }
  }
  key <- c(aic = "AIC", bic = "BIC", rmse = "rmse", rmsle = "rmsle")
  slots <- setdiff(names(comp), c("model", "evzinb"))
  dplyr::bind_rows(lapply(slots, function(slot) {
    cmp <- compared_boot_fit_stats(comp[[slot]])
    dplyr::bind_rows(lapply(metrics, function(m) {
      d <- vapply(seq_along(ev_stats), function(k) {
        a <- ev_stats[[k]]; b <- cmp[[k]]
        if (is.null(a) || is.null(b)) NA_real_ else unname(a[key[[m]]] - b[key[[m]]])
      }, numeric(1))
      tibble::tibble(model = slot, metric = m, difference = d[is.finite(d)])
    }))
  }))
}

#' @rdname compare_fit
#' @param x An \code{evzinbcomp} object.
#' @param metrics Metrics to show.
#' @export
plot.evzinbcomp <- function(x, metrics = c("aic", "bic", "rmse", "rmsle"),
                            exclude_degenerate = TRUE, ...) {
  rlang::check_installed("ggplot2", "for plot.evzinbcomp()")
  metrics <- match.arg(metrics, c("aic", "bic", "rmse", "rmsle"), several.ok = TRUE)
  long <- evinf_compare_fit_long(x, metrics, exclude_degenerate)
  ggplot2::ggplot(long, ggplot2::aes(.data$difference)) +
    ggplot2::geom_density(fill = "grey80", colour = NA) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$model),
                        cols = ggplot2::vars(.data$metric), scales = "free") +
    ggplot2::labs(x = "evinf - compared  (negative favours evinf)",
                  y = "bootstrap density") +
    ggplot2::theme_minimal()
}

#' Stacked tidy / glance for a model comparison
#'
#' @param x An \code{evzinbcomp} object.
#' @param ... Passed to the per-model \code{tidy()} / \code{glance()}.
#' @return A tibble with a leading \code{model} column.
#' @name evzinbcomp-tidiers
#' @export
tidy.evzinbcomp <- function(x, ...) {
  slots <- setdiff(names(x), "evzinb")
  slots <- c("model", setdiff(slots, "model"))
  dplyr::bind_rows(lapply(slots, function(s) {
    td <- tryCatch(suppressWarnings(generics::tidy(x[[s]], ...)), error = function(e) NULL)
    if (is.null(td)) NULL else dplyr::mutate(td, model = s, .before = 1)
  }))
}

#' @rdname evzinbcomp-tidiers
#' @export
glance.evzinbcomp <- function(x, ...) {
  slots <- setdiff(names(x), "evzinb")
  slots <- c("model", setdiff(slots, "model"))
  dplyr::bind_rows(lapply(slots, function(s) {
    gl <- tryCatch(suppressWarnings(generics::glance(x[[s]], ...)), error = function(e) NULL)
    if (is.null(gl)) NULL else dplyr::mutate(gl, model = s, .before = 1)
  }))
}
