# Estimation internals: the EM loop at a fixed threshold.
# See R/em_fit.R for the map of how the em_*.R files fit together.

#' EM iterations for the EVZINB / EVINB mixture at a fixed \eqn{C_{EV}}
#'
#' Runs \code{\link{em_step}} repeatedly, starting from \code{ini.val}, until the
#' convergence rule of \code{control$convergence} is met (by default, the
#' largest absolute parameter change falls below \code{control$max.diff.par}) or
#' \code{control$max.no.em.steps} iterations have been taken. The extreme-value
#' threshold is held at \code{ini.val$C} throughout; the driver
#' (\code{\link{em_fit}}) alternates calls to this routine with the ECME update
#' of \eqn{C_{EV}} (\code{\link{em_profile_c}}).
#'
#' @param y Numeric response vector.
#' @param x_obj List of raw component design matrices (see
#'   \code{\link{em_extend_design}}).
#' @param ini.val List of starting values: \code{Beta.multinom.ZC},
#'   \code{Beta.multinom.PL}, \code{Beta.NB}, \code{Alpha.NB}, \code{Beta.PL},
#'   \code{C}.
#' @param control An \code{\link{evinf_control}} object.
#' @param fixed_zc When \code{TRUE} (EVINB) the zero-inflation multinomial block
#'   is held at \code{ini.val$Beta.multinom.ZC}.
#' @param family An \code{\link{evinf_family}()} object (round9 E.1).
#' @param abandon \code{NULL}, or \code{list(ref, delta)} for the early
#'   abandonment of a fit inside the profile search (round13f A3; see
#'   \code{evinf_control(c_profile_abandon = )}).
#'
#' @return A list with
#'   \describe{
#'     \item{par.mat}{the estimated parameters plus \code{Props} (the E-step
#'       prior state probabilities) and \code{C};}
#'     \item{par.all}{the free parameters as a flat numeric vector;}
#'     \item{resp}{the E-step responsibilities (posterior state probabilities);}
#'     \item{log.lik.vec}{the log-likelihood after each EM step;}
#'     \item{log.lik}{the final log-likelihood;}
#'     \item{converge}{\code{TRUE} if the loop stopped on the tolerance, not the
#'       iteration cap;}
#'     \item{n_em_steps}{the number of EM steps taken;}
#'     \item{abandoned}{with \code{abandon}: whether the fit was abandoned.}
#'   }
#'
#' @seealso \code{\link{em_fit}}, \code{\link{evzinb}()}, \code{\link{evinb}()}
#' @keywords internal
em_fit_fixed_c <- function(y, x_obj, ini.val, control, fixed_zc = FALSE,
                           family = evinf_family(), abandon = NULL) {
  ext <- em_extend_design(x_obj, length(y))

  par <- list(
    Beta.multinom.ZC = ini.val$Beta.multinom.ZC,
    Beta.multinom.PL = ini.val$Beta.multinom.PL,
    Beta.NB          = ini.val$Beta.NB,
    Alpha.NB         = ini.val$Alpha.NB,
    Beta.PL          = ini.val$Beta.PL,
    C                = ini.val$C
  )
  # round14 A3: absent for ev = "pareto".
  par$Beta.Scale <- ini.val$Beta.Scale
  # round14 C3: the M-step keeps every kappa_i >= kappa_floor * C_EV (and,
  # round15 0.3, <= kappa_ceiling * C_EV) but needs a feasible start; a start
  # below the floor (an offset, a jittered start) has its scale intercept
  # raised until it is not, one above the ceiling lowered. round15b A1: the
  # bounds bind on the rows with y >= C_EV only (evinf_kappa_rows()), at
  # this fit's C_EV.
  if (!is.null(par$Beta.Scale)) {
    par$Beta.Scale <- evinf_feasible_scale(ext, par$Beta.Scale,
                                           control$kappa_floor %||% 0.1,
                                           control$kappa_ceiling %||% 1e3,
                                           rows = evinf_kappa_rows(y, par$C))
  }

  max_abs_par_diff <- 100
  i_em <- 1L
  log_lik_vec <- c()
  step <- NULL
  abandoned <- FALSE
  done <- FALSE
  conv <- evinf_convergence_state(control)
  n_scaled_stop <- 0L
  # round14 0.3: what the last scaled check saw, to say why a fit that runs
  # to max.no.em.steps did not converge (evinf_cap_reason()).
  last_check <- NULL

  while (i_em < control$max.no.em.steps && !done) {
    step <- em_step(y, ext, par, control, fixed_zc = fixed_zc, family = family)
    par <- step$par
    max_abs_par_diff <- step$max_abs_par_diff
    log_lik_vec[i_em] <- step$log_lik
    conv <- evinf_convergence_check(conv, step)
    done <- conv$done
    # round13j B: a fit still running after every `scaled_every` steps is
    # also stopped when no parameter moves by more than scaled_tol of its
    # standard error (evinf_scaled_converged()).
    if (!done && conv$scaled_every > 0L && i_em %% conv$scaled_every == 0L) {
      sc <- evinf_scaled_converged(step, y, ext, fixed_zc, family, conv$sc_tol,
                                   fix_scale = isTRUE(control$fix_scale))
      done <- isTRUE(sc)
      if (done) n_scaled_stop <- n_scaled_stop + 1L
      last_check <- evinf_record_check(last_check, sc, step$par, i_em, x_obj)
    }

    cat(
      "Iteration ", i_em,
      ": The max abs diff in parameters is ", max_abs_par_diff,
      ". The function value is ", round(step$log_lik, 4), "\n",
      sep = ""
    )
    i_em <- i_em + 1L
    if (!is.null(abandon) && evinf_abandon_fit(log_lik_vec, abandon)) {
      abandoned <- TRUE
      break
    }
  }

  out <- list(
    par.mat = list(
      Props            = step$upd_obj$prop,
      Beta.multinom.ZC = par$Beta.multinom.ZC,
      Beta.multinom.PL = par$Beta.multinom.PL,
      Beta.NB          = par$Beta.NB,
      Alpha.NB         = par$Alpha.NB,
      Beta.PL          = as.numeric(par$Beta.PL),
      C                = par$C
    ),
    par.all     = step$par_end,
    resp        = step$upd_obj$resp,
    log.lik.vec = log_lik_vec,
    log.lik     = step$log_lik,
    converge    = (i_em < control$max.no.em.steps || n_scaled_stop > 0L) && !abandoned,
    n_em_steps  = i_em - 1L,
    scaled_stop = n_scaled_stop > 0L
  )
  if (!is.null(par$Beta.Scale)) {
    out$par.mat$Beta.Scale <- as.numeric(par$Beta.Scale)
  }
  if (!is.null(abandon)) {
    out$abandoned <- abandoned
  }
  if (!out$converge && !abandoned) {
    out$cap_reason <- evinf_cap_reason(last_check, control$max.no.em.steps)
  }
  out
}

# round14 0.3: the free parameters in em_step()'s par_end order, labelled
# by block and design column ("zero-state coefficient x1").
evinf_flat_par <- function(par, x_obj = NULL) {
  blocks <- list(
    list("zero-state coefficient", par$Beta.multinom.ZC, x_obj$X.multinom.ZC),
    list("extreme-value-state coefficient", par$Beta.multinom.PL, x_obj$X.multinom.PL),
    list("count coefficient", par$Beta.NB, x_obj$X.NB),
    list("NB dispersion", par$Alpha.NB, NULL),
    list("Pareto coefficient", par$Beta.PL, x_obj$X.PL)
  )
  # round14 C1: the scale block of an ev = "gpd" fit.
  if (!is.null(par$Beta.Scale)) {
    blocks <- c(blocks, list(list("scale coefficient", par$Beta.Scale, x_obj$X.Scale)))
  }
  lab <- unlist(lapply(blocks, function(b) {
    k <- length(b[[2]])
    if (is.null(b[[3]]) && k == 1L && b[[1]] == "NB dispersion") return(b[[1]])
    cols <- c("(Intercept)", colnames(b[[3]]))
    if (length(cols) != k) cols <- seq_len(k)
    paste(b[[1]], cols)
  }))
  stats::setNames(as.numeric(unlist(lapply(blocks, `[[`, 2))), lab)
}

# round14 0.3: one scaled check's outcome (sc: TRUE converged, FALSE not yet,
# NA -H not positive definite), with the parameters' movement since the
# previous check.
evinf_record_check <- function(prev, sc, par, i_em, x_obj = NULL) {
  theta <- evinf_flat_par(par, x_obj)
  list(nonpd = is.na(sc), theta = theta, i_em = i_em,
       drift = if (is.null(prev)) NULL else theta - prev$theta,
       window = if (is.null(prev)) NULL else i_em - prev$i_em)
}

# round14 0.3: why a fit ran to max.no.em.steps. On data with no extreme tail
# (or no excess zeros) a state the data do not support drifts slowly toward
# a boundary: e.g. the zero-state intercept toward -Inf on plain NB data,
# with the log-likelihood still rising by about 0.001 a step. The
# log-likelihood's Hessian is then not negative definite, so the scaled
# fallback cannot stop the fit, and it ran on to the cap. The reason names
# the parameter that moved most over the last checked window. NULL when the
# last check found a negative definite Hessian or there was no check.
evinf_cap_reason <- function(check, max_steps) {
  if (is.null(check) || !isTRUE(check$nonpd)) {
    return(NULL)
  }
  head <- sprintf(
    paste0("EM did not converge within max.no.em.steps (%d): the ",
           "log-likelihood's Hessian is not negative definite (a direction ",
           "the data do not identify, such as a state they do not support)"),
    as.integer(max_steps))
  d <- check$drift
  if (is.null(d) || !length(d) || !any(is.finite(d))) {
    return(head)
  }
  j <- which.max(abs(replace(d, !is.finite(d), 0)))
  sprintf("%s, and the %s was still moving (%+.3g over the last %d steps, now %.3g)",
          head, names(d)[j], d[[j]], as.integer(check$window), check$theta[[j]])
}

# Early abandonment of a fit inside the profile search (round13f A3). After
# `abandon$after` (20) EM steps, a fit is stopped when its log-likelihood is
# more than `abandon$delta` units below `abandon$ref` (the best value of the
# search's previous stage) and its last 5 steps together closed less than 1%
# of that gap: it would not reach the best before the iteration cap.
evinf_abandon_fit <- function(ll, abandon) {
  n <- length(ll)
  if (n < (abandon$after %||% 20L) || n < 6L) {
    return(FALSE)
  }
  gap <- abandon$ref - ll[n]
  gain <- ll[n] - ll[n - 5L]
  isTRUE(is.finite(gap) && gap > abandon$delta && gain < 0.01 * gap)
}

# round13j B: the convergence rule of the fixed-C EM
# (evinf_control(convergence = )).
#   "param_abs"  (the default) max |dtheta| <= max.diff.par; the default
#                max.diff.par is 1e-3 since round 13j (0.01 before);
#   "loglik_rel" also |dll| / (|ll| + 1) < loglik_rel_tol;
# either way, every `scaled_every` steps a fit that has not converged is
# also stopped by evinf_scaled_converged().
evinf_convergence_state <- function(control) {
  list(rule = control$convergence %||% "param_abs",
       tol = control$max.diff.par,
       ll_tol = control$loglik_rel_tol %||% 1e-8,
       scaled_every = as.integer(control$scaled_every %||% 0L),
       sc_tol = control$scaled_tol %||% 0.01,
       done = FALSE)
}

evinf_convergence_check <- function(conv, step) {
  d <- step$max_abs_par_diff
  conv$done <- switch(conv$rule,
    param_abs = !(d > conv$tol),
    loglik_rel = {
      dll <- abs(step$log_lik - step$upd_obj$func_val_before_bfgs)
      !(d > conv$tol) && is.finite(dll) &&
        dll / (abs(step$log_lik) + 1) < conv$ll_tol
    },
    stop("unknown convergence rule: ", conv$rule, call. = FALSE)
  )
  conv
}

# round13j B: has a slow fit stopped moving relative to its standard errors?
# TRUE when every free parameter's change in this EM step is below `tol`
# times its standard error from a numerical Hessian at the new parameters.
# On a nearly flat ridge (hks with eight covariates, where an EV-state slope
# is barely identified) the absolute rule keeps going for hundreds of steps
# while the log-likelihood gains a few hundredths; this stops it there.
# NA (round14 0.3; FALSE before) when the Hessian is not negative definite.
evinf_scaled_converged <- function(step, y, ext, fixed_zc, family, tol,
                                   fix_scale = FALSE) {
  se <- evinf_numeric_se(y, ext, step$par, fixed_zc, family, fix_scale = fix_scale)
  if (identical(se, FALSE)) {
    return(NA)
  }
  all(abs(step$delta_par) / se < tol)
}

# Standard errors of the free parameters (em_step()'s par_end order: zero
# multinomial, EV multinomial, count, dispersion, Pareto, and for an
# ev = "gpd" fit the scale block, round14 C1) from a
# forward-difference Hessian of the log-likelihood at `par`. Parameters that
# do not move (the zero block under evinb(), the dispersion of a Poisson
# count state) get Inf. FALSE when -H is not positive definite.
evinf_numeric_se <- function(y, ext, par, fixed_zc, family, h = 1e-3,
                             fix_scale = FALSE) {
  lens <- c(length(par$Beta.multinom.ZC), length(par$Beta.multinom.PL),
            length(par$Beta.NB), 1L, length(par$Beta.PL))
  theta <- c(par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB,
             par$Alpha.NB, par$Beta.PL)
  gpd <- !is.null(par$Beta.Scale)
  if (gpd) {
    lens <- c(lens, length(par$Beta.Scale))
    theta <- c(theta, par$Beta.Scale)
  }
  free <- rep(TRUE, length(theta))
  if (fixed_zc) free[seq_len(lens[1])] <- FALSE
  if (identical(family$count, "poisson")) free[sum(lens[1:3]) + 1L] <- FALSE
  if (gpd && fix_scale) free[sum(lens[1:5]) + seq_len(lens[6])] <- FALSE
  cc <- evinf_family_count_code(family)
  zc <- evinf_family_zero_code(family)
  ev <- evinf_family_ev_code(family)  # round14 B3
  idx <- rep(seq_along(lens), lens)
  f <- function(th) {
    b <- split(th, idx)
    log_lik_fun(b[[1]], b[[2]], b[[3]], b[[4]], b[[5]], par$C,
                ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
                ext$offset_zc, ext$offset_pl_mult, ext$weights, cc, zc,
                ext$has_weights, ev, ext$sc, if (gpd) b[[6]], ext$offset_sc)
  }
  j <- which(free)
  k <- length(j)
  hj <- h * pmax(1, abs(theta[j]))
  f0 <- f(theta)
  f1 <- vapply(seq_len(k), function(a) {
    th <- theta
    th[j[a]] <- th[j[a]] + hj[a]
    f(th)
  }, numeric(1))
  H <- matrix(0, k, k)
  for (a in seq_len(k)) {
    for (b in a:k) {
      th <- theta
      th[j[a]] <- th[j[a]] + hj[a]
      th[j[b]] <- th[j[b]] + hj[b]
      H[a, b] <- H[b, a] <- (f(th) - f1[a] - f1[b] + f0) / (hj[a] * hj[b])
    }
  }
  if (!all(is.finite(H))) {
    return(FALSE)
  }
  V <- tryCatch(chol2inv(chol(-H)), error = function(e) NULL)
  if (is.null(V) || anyNA(V) || any(diag(V) <= 0)) {
    return(FALSE)
  }
  se <- rep(Inf, length(theta))
  se[j] <- sqrt(diag(V))
  se
}

# round14 C3: raise the scale intercept (the design's first column) just
# enough that every row's log(kappa_i / C_EV) = z_i' beta_sc + offset_i is at
# least log(kappa_floor). round15 0.3: first lower it just enough that every
# row's is at most log(kappa_ceiling); where the rows' spread exceeds
# kappa_ceiling / kappa_floor both cannot hold, and the floor wins. A
# feasible start is returned unchanged. round15b A1: `rows` (logical, NULL
# for all) are the rows the bounds bind on, those with y >= C_EV
# (evinf_kappa_rows()); with none, the start is returned unchanged.
evinf_feasible_scale <- function(ext, beta_sc, kappa_floor, kappa_ceiling = Inf,
                                 rows = NULL) {
  t0 <- drop(ext$sc %*% beta_sc) + ext$offset_sc
  if (!is.null(rows)) {
    t0 <- t0[rows]
  }
  if (!length(t0)) {
    return(beta_sc)
  }
  over <- max(t0) - log(kappa_ceiling)
  if (over > 0) {
    beta_sc[1] <- beta_sc[1] - over
    t0 <- t0 - over
  }
  short <- log(kappa_floor) - min(t0)
  if (short > 0) {
    beta_sc[1] <- beta_sc[1] + short
  }
  beta_sc
}
