# Bootstrap confidence intervals (round13i B1): the one place an interval is
# made from bootstrap draws, for confint(), tidy() and every
# predict(..., confint = TRUE) path.

# The interval types, the first the default.
.evinf_ci_types <- c("percentile", "basic", "normal", "bc")

#' Bootstrap confidence interval from draws
#'
#' @param theta_hat The full-sample estimate: a number, or a vector with one
#'   element per column of \code{draws}.
#' @param draws The bootstrap draws: a vector (with a single
#'   \code{theta_hat}), or a matrix with one column per estimate.
#' @param level Confidence level.
#' @param type One of \code{"percentile"} (the quantiles of the draws),
#'   \code{"basic"} (\eqn{2\hat\theta - q}, the quantiles reflected about the
#'   estimate), \code{"normal"} (\eqn{\hat\theta \pm z \cdot sd}) or
#'   \code{"bc"} (bias-corrected percentile).
#' @return A two-column matrix (lower, upper), one row per estimate.
#' @details \code{"bc"}: \eqn{z_0 = \Phi^{-1}(p_0)}, \eqn{p_0} the share of
#'   draws below \eqn{\hat\theta}, a draw equal to it counting one half (so
#'   a parameter on a discrete grid, such as \code{c_ev}, is not pushed to one
#'   side by ties); \eqn{p_0} is kept within \eqn{[1/(2B), 1 - 1/(2B)]}. The
#'   interval is the draws' quantiles at \eqn{\Phi(2 z_0 \pm z_{1-a})}.
#'   Quantiles are \code{stats::quantile()}'s default (type 7), as before.
#' @keywords internal
evinf_boot_interval <- function(theta_hat, draws, level, type = "percentile") {
  type <- match.arg(type, .evinf_ci_types)
  if (!is.matrix(draws)) {
    draws <- matrix(draws, ncol = 1L)
  }
  if (length(theta_hat) != ncol(draws)) {
    stop("evinf_boot_interval(): one theta_hat per column of draws.", call. = FALSE)
  }
  a <- (1 - level) / 2
  out <- matrix(NA_real_, ncol(draws), 2L)
  for (j in seq_len(ncol(draws))) {
    x <- draws[, j]
    th <- theta_hat[[j]]
    out[j, ] <- switch(
      type,
      percentile = stats::quantile(x, c(a, 1 - a), names = FALSE),
      basic = 2 * th - stats::quantile(x, c(1 - a, a), names = FALSE),
      normal = th + c(-1, 1) * stats::qnorm(1 - a) * stats::sd(x),
      bc = {
        B <- length(x)
        p0 <- (sum(x < th) + 0.5 * sum(x == th)) / B
        p0 <- min(max(p0, 0.5 / B), 1 - 0.5 / B)
        z0 <- stats::qnorm(p0)
        stats::quantile(x, stats::pnorm(2 * z0 + stats::qnorm(c(a, 1 - a))),
                        names = FALSE)
      }
    )
  }
  rownames(out) <- colnames(draws)
  out
}

# Intervals for draws in long form (an `id` or `term` column and a value
# column), each group against its own estimate: `theta_hat` is named by the
# group's key, or NULL for the percentile interval, which needs none. Returns
# a tibble of the key and two interval columns named by `cols`, one row per
# group in the order of sort(unique(key)), as dplyr::summarize() would.
evinf_boot_interval_long <- function(long, key, value, theta_hat, level, type,
                                     cols = c("conf.low", "conf.high")) {
  groups <- split(long[[value]], long[[key]])
  keys <- sort(unique(long[[key]]))
  groups <- groups[as.character(keys)]
  ci <- t(vapply(seq_along(keys), function(i) {
    th <- if (is.null(theta_hat)) NA_real_ else theta_hat[[as.character(keys[i])]]
    evinf_boot_interval(th, groups[[i]], level, type)[1, ]
  }, numeric(2)))
  out <- tibble::tibble(!!key := keys, !!cols[1] := ci[, 1], !!cols[2] := ci[, 2])
  out
}

# The ci_lb / ci_ub columns of a predict(..., confint = TRUE) path, from the
# per-replicate predictions `boot_list` (tibbles with an `id` column, one row
# per newdata row, and the prediction in column `col`), in id order. The
# percentile interval is computed exactly as before round13i; every other
# type is centred on `theta`, the original fit's predictions in id order.
evinf_ci_by_id <- function(boot_list, col, conf_level, ci_type = "percentile",
                           theta = NULL) {
  long <- dplyr::bind_rows(boot_list)
  if (identical(ci_type, "percentile")) {
    qs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
    return(long %>%
      dplyr::group_by(.data$id) %>%
      dplyr::summarize(ci_lb = stats::quantile(.data[[col]], qs[1]),
                       ci_ub = stats::quantile(.data[[col]], qs[2])) %>%
      dplyr::select(-"id"))
  }
  ids <- sort(unique(long$id))
  if (length(theta) != length(ids)) {
    stop("evinf_ci_by_id(): one original prediction per newdata row.", call. = FALSE)
  }
  evinf_boot_interval_long(long, "id", col, stats::setNames(as.numeric(theta), ids),
                           conf_level, ci_type, cols = c("ci_lb", "ci_ub")) %>%
    dplyr::select(-"id")
}
