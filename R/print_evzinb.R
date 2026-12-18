#' EVZINB print function
#'
#' @param x A fitted evzinb model
#' @param ... Not used
#' @return \code{x}, invisibly.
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
#' print(model)
#' }
print.evzinb <- function(x, ...) {
  evinf_print_fit(x, "EVZINB", zi = TRUE)
}

# Shared body for print.evzinb() / print.evinb().
evinf_print_fit <- function(x, kind, zi) {
  fmt_formula <- function(f) paste(deparse(f), collapse = " ")
  n_boot <- evinf_boot_counts(x)
  c.lim <- x$control$c.lim
  on_boundary <- !is.null(x$c_profile) &&
    (x$coef$C <= min(x$c_profile$c) || x$coef$C >= max(x$c_profile$c))

  fam <- x$family %||% evinf_family()
  # round15 F4 (D17): a gpd fit's family line names the EV state and marks it
  # experimental, and its scale formula follows the Pareto one. A Pareto
  # fit's output is unchanged.
  gpd <- evinf_is_gpd(x)
  cat('\n', paste0('Fitted ', kind, ' model (', fam$count, ' count, ', fam$zero,
                   ' zero', if (gpd) ', gpd EV state [experimental]',
                   ') with formulas:'),
      '\n NB:    ', fmt_formula(x$formulas$formula_nb), sep = ' ')
  if (zi) {
    cat('\n ZI:    ', fmt_formula(x$formulas$formula_zi), sep = ' ')
  }
  cat('\n EVI:   ', fmt_formula(x$formulas$formula_evi),
      '\n Pareto:', fmt_formula(x$formulas$formula_pareto), sep = ' ')
  if (gpd) {
    cat('\n Scale: ', fmt_formula(x$formulas$formula_scale), sep = ' ')
  }
  # The leading '' keeps the separating space the single cat() call before
  # round 15 put here, so a Pareto fit's output is byte-identical.
  cat('', '\n ______',
      '\n Converged:                     ', isTRUE(x$converge),
      '\n C_EV:                          ', x$coef$C,
      '\n Candidate range for C_EV:      ',
      if (is.null(c.lim)) 'default' else paste0('[', c.lim[1], ', ', c.lim[2], ']'),
      if (isTRUE(x$c_lim_default)) ' (data-driven)' else '',
      '\n Observations at or above C_EV: ', sum(x$data$y >= x$coef$C),
      '\n Parameters:                    ', length(x$par.all),
      '\n Bootstraps (failed, degenerate):',
      if (is.na(n_boot$n_bootstraps)) 'none' else
        paste0(n_boot$n_bootstraps, ' (', n_boot$n_failed_bootstraps, ', ',
               n_boot$n_degenerate_bootstraps, ')'),
      sep = ' ')
  if (isTRUE(n_boot$n_failed_bootstraps + n_boot$n_degenerate_bootstraps > 0)) {
    cat('\n   (call failed_bootstraps() for the details)')
  }
  n_c_bnd <- x$n_c_on_boundary
  n_boot_total <- if (is.null(x$bootstraps)) NA_integer_ else length(x$bootstraps)
  if (on_boundary) {
    cat('\n Note: C_EV lies on the boundary of the candidate range')
    if (isTRUE(n_c_bnd > 0)) {
      cat(' (and in ', n_c_bnd, ' of ', n_boot_total,
          ' bootstrap replicates)', sep = '')
    }
    cat('.')
  } else if (isTRUE(n_c_bnd > 0)) {
    cat('\n Note: C_EV reached the boundary of the candidate range in ',
        n_c_bnd, ' of ', n_boot_total, ' bootstrap replicates.', sep = '')
  }
  if (isTRUE(x$loglik_recomputed)) {
    cat('\n Note: log-likelihood / AIC / BIC recomputed from the returned parameters.')
  }
  min_alpha_pl <- if (is.null(x$fitted$alpha.pl)) NA_real_ else min(x$fitted$alpha.pl)
  alpha_pl_floor <- x$control$alpha_pl_floor %||% 0.01
  if (isTRUE(is.finite(min_alpha_pl) && min_alpha_pl < alpha_pl_floor)) {
    cat('\n Note: fitted Pareto shape (alpha_pl) has collapsed for at least one',
        'observation (min = ', signif(min_alpha_pl, 3),
        '); predictions involving it are floored at alpha_pl_floor = ',
        alpha_pl_floor, '. See glance()$min_alpha_pl.', sep = '')
  }
  if (gpd) {
    evinf_print_kappa_notes(x)
  }
  if (!is.null(x$starts)) {
    # round10 G.1 (audit §5.10)
    st <- evinf_n_starts_at_best(x)
    cat('\n Note: ', st$n_starts_at_best, ' of ', st$n_starts,
        ' starts reached the best log-likelihood (within 1e-4).', sep = '')
  }
  cat('\n')
  invisible(x)
}

#' EVINB print function
#'
#' @param x A fitted evinb model
#' @param ... Not used
#' @return \code{x}, invisibly.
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
#' print(model)
#' }
print.evinb <- function(x, ...) {
  evinf_print_fit(x, "EVINB", zi = FALSE)
}

#' Print method for compare_models() output
#'
#' Shows the compared models, a compact \code{\link{glance}()} table (one row
#' per slot, key fit statistics only), and the paired bootstrap comparison
#' from \code{\link{compare_fit}()} (round10 I.4, audit §5.9) -- previously
#' only the compared-model names and bootstrap count.
#'
#' @section Hurdle sign convention (round13 C1): \code{pscl::hurdle()} fits
#'   its own zero-hurdle component on \eqn{P(Y > 0)}; when a \code{hurdle}
#'   slot is present, its zero-component coefficients (see
#'   \code{tidy(x$hurdle, component = "zero")}) are reported negated onto
#'   evinf's own zero-state scale (\eqn{P(\text{zero state})}), so the signs
#'   are the exact negatives of what \code{pscl::hurdle()} itself prints and
#'   a side-by-side coefficient table reads directly, row for row.
#'   \code{coef(x$hurdle$full_run)} gives \code{pscl}'s own, unnegated,
#'   coefficients. See \code{\link{evinf_family}}.
#'
#' @param x An \code{evzinbcomp} object returned by \code{\link{compare_models}}.
#' @param metrics Metrics for the \code{compare_fit()} table; see there.
#' @param ... Not used
#' @return \code{x}, invisibly.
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
#' print(compare_models(model, init_theta = 0.3))
#' }
print.evzinbcomp <- function(x, metrics = c("aic", "bic", "rmse", "rmsle"), ...) {
  comp_slots <- setdiff(names(x), c('model', 'evzinb'))
  comp_class <- class(x$model)

  cat('\n', 'Model comparison of ', comp_class,
      '\n ', 'Compared models: ', paste(comp_slots, collapse = ', '),
      '\n ', 'Number of compared models: ', length(comp_slots),
      '\n Number of bootstraps:', length(x$model$bootstraps), '\n\n', sep = '')

  gl <- tryCatch(glance.evzinbcomp(x), error = function(e) NULL)
  if (!is.null(gl)) {
    cols <- intersect(c("model", "nobs", "npar", "logLik", "aic", "bic"), names(gl))
    df <- as.data.frame(gl[, cols, drop = FALSE])
    round_cols <- intersect(c("logLik", "aic", "bic"), names(df))
    df[round_cols] <- lapply(df[round_cols], round, digits = 1)
    cat("Fit summary\n")
    print(df, row.names = FALSE)
    cat("\n")
  }

  cf <- tryCatch(compare_fit(x, metrics = metrics), error = function(e) NULL)
  if (!is.null(cf)) {
    print(cf)
  }

  invisible(x)
}


#' Print methods for evzinb / evinb summaries
#'
#' @param x A \code{summary.evzinb} or \code{summary.evinb} object.
#' @param digits Number of significant digits for the coefficient tables.
#' @param signif.stars Logical; show significance stars.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @name print.summary.evzinb
#' @export
print.summary.evzinb <- function(x, digits = max(3L, getOption("digits") - 3L),
                                 signif.stars = getOption("show.signif.stars"), ...) {
  evinf_print_summary(x, 'EVZINB', digits = digits, signif.stars = signif.stars)
}

#' @rdname print.summary.evzinb
#' @export
print.summary.evinb <- function(x, digits = max(3L, getOption("digits") - 3L),
                                signif.stars = getOption("show.signif.stars"), ...) {
  evinf_print_summary(x, 'EVINB', digits = digits, signif.stars = signif.stars)
}

# Shared formatter for print.summary.evzinb() / print.summary.evinb().
evinf_print_summary <- function(x, model_type, digits, signif.stars) {

  fam <- x$family %||% evinf_family()
  # round9 E.1: the label names whichever count distribution was actually fit.
  count_label <- if (fam$count == "poisson") "Count component (Poisson)" else
    "Count component (negative binomial)"
  comp_labels <- c(count = count_label,
                   zero = 'Zero-inflation component',
                   evi = 'Extreme-value inflation component',
                   pareto = 'Pareto (extreme value) component',
                   scale = 'EV-state scale (log kappa / C_EV)')

  cat(model_type, 'model summary\n')
  cat(strrep('=', nchar(model_type) + 14), '\n', sep = '')

  n_boot_used <- x$n_bootstraps_used %||% NA_integer_

  for (cn in names(x$coefficients)) {
    tab <- x$coefficients[[cn]]
    cat('\n', comp_labels[[cn]], '\n', sep = '')

    # audit0.10 §1.2: standard_error = FALSE / approx_t_value = FALSE drop the
    # `se` / `approx_t` columns, so cs.ind/tst.ind must be derived from which
    # columns are actually present rather than assumed from ncol(m).
    orig_names <- setdiff(names(tab), 'Variable')
    m <- as.matrix(tab[, orig_names, drop = FALSE])
    rownames(m) <- tab$Variable
    colnames(m) <- vapply(orig_names, function(nm) switch(nm,
      Estimate = 'Estimate', se = 'Std. Error', approx_t = 'approx t',
      bootstrap_p = 'Pr(boot)', approx_p = 'Pr(>|t|)', nm), character(1))

    cs_ind <- which(orig_names %in% c('Estimate', 'se'))
    tst_ind <- which(orig_names == 'approx_t')
    p_col <- which(orig_names %in% c('bootstrap_p', 'approx_p'))
    # audit0.10 §1.11: a bootstrap p-value from n_boot_used draws can never
    # resolve below ~1/n_boot_used; show "< 1/B" (e.g. "<0.01" for 100 usable
    # bootstraps) there instead of the default eps.Pvalue's "<2e-16", which
    # implies a precision the bootstrap never had. The tiny relative nudge
    # makes the floored value itself (exactly 1/B) also print with "<",
    # since format.pval()/printCoefmat() only do that for values strictly
    # below eps.Pvalue.
    eps_pvalue <- if ('bootstrap_p' %in% orig_names && isTRUE(n_boot_used > 0)) {
      (1 / n_boot_used) * (1 + 1e-8)
    } else {
      .Machine$double.eps
    }
    stats::printCoefmat(m, digits = digits,
                        signif.stars = signif.stars && length(p_col) > 0,
                        has.Pvalue = length(p_col) > 0,
                        P.values = length(p_col) > 0,
                        cs.ind = cs_ind,
                        tst.ind = tst_ind,
                        eps.Pvalue = eps_pvalue,
                        na.print = '')
  }

  if (!is.null(x$ev_derived)) {
    evinf_print_ev_derived(x$ev_derived, digits)
  }

  ms <- x$model_statistics
  cat('\n', strrep('-', 40), '\n', sep = '')
  # round9 E.1: a Poisson count state has no Alpha.NB (Alpha_nb is a length-1
  # NA_real_ vector, not empty, so this indexes safely and prints "NA").
  alpha_nb_est <- if ("Alpha_NB" %in% names(ms$Alpha_nb)) ms$Alpha_nb[['Alpha_NB']] else NA_real_
  cat('alpha_NB: ', signif(alpha_nb_est, digits),
      '   C_EV: ', ms$C[['C']], '\n', sep = '')
  if (!is.null(ms$n_above_c)) {
    cat('Observations at or above C_EV: ', ms$n_above_c, '\n', sep = '')
  }

  props <- x$component_proportions
  cat('Mean state proportions:  ',
      paste(sprintf('%s = %.3f', props$state, props$mean_prop), collapse = '   '),
      '\n', sep = '')

  cat('Observations: ', ms$Obs[['Obs']],
      '   Parameters: ', ms$Obs[['pars']],
      '   df: ', ms$Obs[['df']], '\n', sep = '')
  cat('logLik: ', signif(ms$fit[['logLik']], digits),
      '   AIC: ', signif(ms$fit[['AIC']], digits),
      '   BIC: ', signif(ms$fit[['BIC']], digits),
      '   Converged: ', isTRUE(ms$converged), '\n', sep = '')
  if (isTRUE(ms$loglik_recomputed)) {
    cat('Note: log-likelihood / AIC / BIC recomputed from the returned ',
        'parameters (differed from the EM trace maximum).\n', sep = '')
  }

  n_failed <- x$n_failed_bootstraps
  n_degen <- x$n_degenerate_bootstraps %||% NA_integer_
  cat('Bootstraps: ', if (is.na(n_failed)) 'none (bootstrap = FALSE)' else
      paste0('failed = ', n_failed, ', degenerate = ',
             if (is.na(n_degen)) 0L else n_degen), '\n', sep = '')
  kb <- x$kappa_bounds
  if (!is.null(kb)) {
    cat('Scale bounds (kappa / C_EV in [', kb$kappa_floor, ', ', kb$kappa_ceiling,
        ']): fit at floor = ', kb$floor, ', at ceiling = ', kb$ceiling, sep = '')
    if (!is.na(kb$boot_floor)) {
      cat('; usable bootstraps at floor = ', sprintf('%.2f', kb$boot_floor),
          ', at ceiling = ', sprintf('%.2f', kb$boot_ceiling), sep = '')
    }
    cat('\n')
  }
  # round15b B1 (D20): many replicates at a scale bound.
  if (!is.null(x$bound_note)) {
    cat(strwrap(x$bound_note), sep = '\n')
  }

  invisible(x)
}

# round15 F4b: the derived EV-state parameters of a gpd summary. A quantity
# that is the same for every observation (intercept-only formula_pareto
# and/or formula_scale) is shown as a single value.
evinf_print_ev_derived <- function(d, digits) {
  tab <- d$table
  labels <- c(alpha = 'alpha (tail index)', kappa = 'kappa (scale)',
              kappa_ratio = 'kappa / C_EV', xi = 'xi = 1/alpha',
              sigma = 'sigma = kappa/alpha')
  cat('\nEV-state parameters (derived)\n')
  has_ci <- 'median_lo' %in% names(tab)
  fmt <- function(v) formatC(signif(v, digits), digits = digits, format = 'g')
  rows <- lapply(seq_len(nrow(tab)), function(i) {
    r <- tab[i, ]
    single <- isTRUE(r$min == r$max)
    c(quantity = labels[[r$quantity]],
      min = if (single) '' else fmt(r$min),
      median = fmt(r$median),
      max = if (single) '' else fmt(r$max),
      ci = if (has_ci) paste0('[', fmt(r$median_lo), ', ', fmt(r$median_hi), ']') else NULL)
  })
  m <- do.call(rbind, rows)
  colnames(m) <- c('', 'min', if (all(tab$min == tab$max)) 'value' else 'median', 'max',
                   if (has_ci) paste0(100 * d$level, '% CI (median)'))
  print(m[, -1, drop = FALSE] |> `rownames<-`(m[, 1]), quote = FALSE, right = TRUE)
  cat('pure Pareto (kappa = C_EV) at median covariates: kappa/C_EV = ',
      fmt(d$ratio_at_median), sep = '')
  if (all(is.finite(d$ratio_at_median_ci))) {
    cat(' [', fmt(d$ratio_at_median_ci[1]), ', ', fmt(d$ratio_at_median_ci[2]), ']',
        sep = '')
  }
  cat(' (1 is the Pareto)\n')
  invisible(d)
}

# round15 F4: print()'s notes on a gpd fit's scale at its bounds.
evinf_print_kappa_notes <- function(x) {
  if (isTRUE(x$kappa_at_floor)) {
    cat('\n Note: the GPD scale is at its floor (kappa / C_EV = ',
        x$control$kappa_floor %||% 0.1, ') for at least one exceedance (y >= C_EV).',
        sep = '')
  }
  if (isTRUE(x$kappa_at_ceiling)) {
    cat('\n Note: the GPD scale is at its ceiling (kappa / C_EV = ',
        x$control$kappa_ceiling %||% 1e3, '): the EV tail is close to geometric.',
        sep = '')
  }
}
