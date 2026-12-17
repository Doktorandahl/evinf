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

  max_abs_par_diff <- 100
  i_em <- 1L
  log_lik_vec <- c()
  step <- NULL
  abandoned <- FALSE
  done <- FALSE
  conv <- evinf_convergence_state(control)
  n_scaled_stop <- 0L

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
      done <- evinf_scaled_converged(step, y, ext, fixed_zc, family, conv$sc_tol)
      if (done) n_scaled_stop <- n_scaled_stop + 1L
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
  if (!is.null(abandon)) {
    out$abandoned <- abandoned
  }
  out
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
# FALSE when the Hessian is not negative definite.
evinf_scaled_converged <- function(step, y, ext, fixed_zc, family, tol) {
  se <- evinf_numeric_se(y, ext, step$par, fixed_zc, family)
  if (identical(se, FALSE)) {
    return(FALSE)
  }
  all(abs(step$delta_par) / se < tol)
}

# Standard errors of the free parameters (em_step()'s par_end order: zero
# multinomial, EV multinomial, count, dispersion, Pareto) from a
# forward-difference Hessian of the log-likelihood at `par`. Parameters that
# do not move (the zero block under evinb(), the dispersion of a Poisson
# count state) get Inf. FALSE when -H is not positive definite.
evinf_numeric_se <- function(y, ext, par, fixed_zc, family, h = 1e-3) {
  lens <- c(length(par$Beta.multinom.ZC), length(par$Beta.multinom.PL),
            length(par$Beta.NB), 1L, length(par$Beta.PL))
  theta <- c(par$Beta.multinom.ZC, par$Beta.multinom.PL, par$Beta.NB,
             par$Alpha.NB, par$Beta.PL)
  free <- rep(TRUE, length(theta))
  if (fixed_zc) free[seq_len(lens[1])] <- FALSE
  if (identical(family$count, "poisson")) free[sum(lens[1:3]) + 1L] <- FALSE
  cc <- evinf_family_count_code(family)
  zc <- evinf_family_zero_code(family)
  idx <- rep(seq_along(lens), lens)
  f <- function(th) {
    b <- split(th, idx)
    log_lik_fun(b[[1]], b[[2]], b[[3]], b[[4]], b[[5]], par$C,
                ext$zc, ext$pl_mult, ext$nb, ext$pl, y, ext$offset,
                ext$offset_zc, ext$offset_pl_mult, ext$weights, cc, zc,
                ext$has_weights)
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
