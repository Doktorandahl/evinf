#' Add more bootstrap replicates to a fitted model
#'
#' Fits \code{n} additional bootstrap replicates with the same block structure
#' and appends them, so you don't have to refit everything when the original
#' number turns out to be too few.
#'
#' @param object A fitted \code{evzinb} / \code{evinb} model (with bootstraps).
#' @param n Number of additional bootstrap replicates.
#' @param boot_seed RNG seed for this batch. Each batch needs its own seed:
#'   the bootstrap stream is fully determined by the seed, so reusing one that
#'   the model (or an earlier \code{add_bootstraps()} call) already used would
#'   silently duplicate those draws and is an error. When \code{NULL} a fresh
#'   seed is drawn and recorded in \code{object$boot_seeds}.
#' @inheritParams evzinb
#' @param verbose Show a progress bar.
#'
#' @inheritSection evzinb Parallel processing
#' @inheritSection evzinb Reproducibility
#'
#' @return The model with \code{n} more replicates in \code{object$bootstraps}
#'   (names continue \code{bootstrap_<k>}).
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
#' model <- add_bootstraps(model, 5)
#' }
add_bootstraps <- function(object, n, boot_seed = NULL, multicore = NULL,
                           ncores = NULL, verbose = FALSE) {
  if (!inherits(object, c("evzinb", "evinb"))) {
    stop("`object` must be a fitted evzinb / evinb model.", call. = FALSE)
  }
  if (is.null(object$bootstraps)) {
    stop("`object` has no bootstraps; refit with bootstrap = TRUE.", call. = FALSE)
  }
  n <- as.integer(n)
  if (is.na(n) || n < 1L) {
    stop("`n` must be a positive integer.", call. = FALSE)
  }

  # Reusing a seed replays the exact same L'Ecuyer stream, silently duplicating
  # the existing draws (audit N4). Draw one when NULL so it is always recorded.
  used <- unlist(object$boot_seeds)
  if (!is.null(boot_seed) && boot_seed %in% used) {
    stop("`boot_seed` = ", boot_seed, " was already used for this model's ",
         "bootstraps; reusing it would duplicate existing draws. Pass a ",
         "different seed.", call. = FALSE)
  }
  if (is.null(boot_seed)) {
    repeat {
      boot_seed <- sample.int(.Machine$integer.max, 1L)
      if (!boot_seed %in% used) break
    }
  }

  runner <- if (inherits(object, "evzinb")) bootrun_evzinb else bootrun_evinb
  block2 <- object$block_vec
  time2 <- object$time_vec
  # round10 0.4: re-validate here too (defense-in-depth; the original fit
  # already passed this at evzinb()/evinb() time) -- see evinf_validate_time().
  evinf_validate_time(nrow(object$data$data), object$bootstrap_scheme, block2, time2)
  start <- length(object$bootstraps)
  boot_spec <- evinf_boot_spec(object)

  new_boots <- evinf_with_plan(multicore, ncores, {
    evinf_pmap(
      seq_len(n),
      evinf_boot_one,
      runner = runner, spec = boot_spec, blk = block2, tv = time2,
      seed = boot_seed, label = "bootstrap", verbose = verbose,
      chunk_size = object$control$chunk_size
    )
  })
  names(new_boots) <- paste0("bootstrap_", start + seq_len(n))

  object$bootstraps <- c(object$bootstraps, new_boots)
  object$boot_seeds <- c(object$boot_seeds, list(boot_seed))
  object$n_c_on_boundary <- evinf_warn_c_boundary(object, object$bootstraps)
  object
}
