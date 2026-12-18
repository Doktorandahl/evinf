#' Control settings for evzinb() / evinb()
#'
#' Bundles the ~20 tuning arguments of the EM fitting routine into a single
#' object, in the style of \code{stats::glm.control()} or
#' \code{pscl::zeroinfl.control()}. Pass the result as the \code{control}
#' argument of \code{\link{evzinb}()} / \code{\link{evinb}()}.
#'
#' @param max.diff.par EM convergence tolerance: the algorithm has converged when
#'   the maximum absolute change in the parameter estimates falls below this
#'   (see also \code{convergence}). The default is \code{1e-3} since round 13j;
#'   it was \code{0.01} before. With \code{0.01}, bootstrap replicates, which
#'   start at the full-sample estimates, stopped before they had moved far
#'   enough: in a simulation with 100 data sets of 1000 observations, the
#'   bootstrap standard deviations of the zero- and extreme-value-state
#'   coefficients were 76-92\% of their sampling standard deviations, and the
#'   shortfall grew with the sample size (65-79\% at n = 3000), because a
#'   fixed absolute change is a larger share of a smaller standard error. At
#'   \code{1e-3}, replicates recover 96-99\% of the spread of replicates
#'   converged to \code{1e-4}, at 2.4--2.9 times the bootstrap time and
#'   1.3--1.45 times the full-sample time of \code{0.01}. \code{max.diff.par = 0.01} restores the old
#'   rule. The EM log-likelihood can have close local optima; a tighter tolerance
#'   reduces (without eliminating) the chance that two \pkg{future} backends run
#'   with the same \code{boot_seed} settle in different ones (see the
#'   \strong{Reproducibility} section of \code{?\link{evzinb}}).
#' @param convergence The stopping rule of the EM at a fixed \eqn{C_{EV}}
#'   (round 13j). \code{"param_abs"} (the default) stops when the largest
#'   absolute parameter change of an EM step is at most \code{max.diff.par}.
#'   \code{"loglik_rel"} also requires the relative change of the
#'   log-likelihood, \eqn{|\Delta\ell| / (|\ell| + 1)}, to be below
#'   \code{loglik_rel_tol}. It is stricter: in round 13j's simulation it
#'   recovered over 99\% of the bootstrap spread of fully converged replicates
#'   at every sample size, against 96-99\% for the default, at 1.35-1.45
#'   times the default's bootstrap time. The rule applies to every EM run: the full-sample fit, the
#'   \eqn{C_{EV}} search and bootstrap replicates.
#' @param loglik_rel_tol The tolerance on the relative log-likelihood change
#'   of \code{convergence = "loglik_rel"}.
#' @param scaled_every,scaled_tol A fallback for slow fits (round 13j). An EM
#'   run at a fixed \eqn{C_{EV}} that has not met \code{convergence} after a
#'   multiple of \code{scaled_every} steps also stops when no parameter
#'   changed in the last step by more than \code{scaled_tol} times its
#'   standard error, computed from a numerical Hessian of the log-likelihood
#'   there. On a nearly flat ridge, where a coefficient is barely identified
#'   (\code{hks} with eight covariates), the absolute rule otherwise runs for
#'   hundreds of steps while the log-likelihood gains a few hundredths, and
#'   bootstrap replicates reach \code{max.no.em.steps} and are dropped as
#'   degenerate (5 of 6 on that model). Such a stop counts as converged.
#'   \code{scaled_every = 0} turns the fallback off; with
#'   \code{max.diff.par = 0.01} that is the rule before round 13j.
#' @param max.no.em.steps Maximum number of EM steps.
#' @param max.no.em.steps.warmup Number of EM steps in each warm-up round.
#' @param c.lim \code{NULL} or a numeric vector of length 2. The candidate set for
#'   \eqn{C_{EV}} is the unique observed response values within this range.
#'   \code{NULL} (the default) uses a data-driven range (see Details).
#' @param prune.c.range \code{FALSE}, or a number in \[0, 1): thin the candidate
#'   set to about \code{length(c.lim) * (1 - prune.c.range)} values.
#' @param max.upd.par.zc.multinomial,max.upd.par.pl.multinomial,max.upd.par.nb,max.upd.par.pl
#'   Maximum parameter-change step sizes for the zero-inflation, extreme-value
#'   inflation, count and Pareto components.
#' @param no.m.bfgs.steps.multinomial,no.m.bfgs.steps.nb,no.m.bfgs.steps.pl
#'   Number of BFGS steps per M-step for the multinomial, count and Pareto blocks.
#' @param pdf.pl.type Which Pareto-block derivatives the M-step uses for
#'   \eqn{\beta_{PL}}: \code{"exact"} (the default since evinf 1.0.0.9000)
#'   uses the gradient/Hessian of the \emph{discretised} Pareto log-pmf that
#'   the likelihood itself always uses; \code{"approx"} (the default before)
#'   uses the gradient/Hessian of the \emph{continuous} Pareto log-density.
#'   This only changes the Newton step taken each M-step, not what is being
#'   maximised, but \code{"approx"}'s steps aim at the continuous MLE, so its
#'   fits stop short of the discrete one: in simulation they reach a slightly
#'   lower log-likelihood and add about +0.02 to the upward small-sample bias
#'   of the Pareto intercept (round 13j, Part D). \code{"approx"} is kept to
#'   reproduce earlier fits.
#' @param eta.int Interval for the eta line search, a numeric vector of length 2.
#' @param init.Beta.multinom.ZC,init.Beta.multinom.PL,init.Beta.NB,init.Beta.PL,init.Beta.Scale
#'   Optional starting values for the component coefficient vectors (\code{NULL}
#'   starts at zero). \code{init.Beta.Scale} is the scale block of an
#'   \code{evinf_family(ev = "gpd")} fit (round 14), whose zero start is the
#'   Pareto model; it is ignored for \code{ev = "pareto"}.
#' @param kappa_floor For \code{evinf_family(ev = "gpd")} fits (round 14): the
#'   smallest scale the extreme-value state may take, as a share of
#'   \eqn{C_{EV}}: every exceedance's \eqn{\kappa_i \ge}
#'   \code{kappa_floor} \eqn{\times C_{EV}}, where the exceedances are the
#'   observations with \eqn{y_i \ge C_{EV}} (in a bootstrap replicate, the
#'   resample's, counted with their multiplicity), the only ones with
#'   extreme-value-state likelihood. A number in \eqn{(0, 1]},
#'   default 0.1. As \eqn{\kappa \to 0} the generalized Pareto puts all its
#'   mass at \eqn{C_{EV}}, so on data with a spike (heaping) at one value the
#'   likelihood can be raised without bound by letting \eqn{\kappa} collapse
#'   there; the floor rules that out. At \eqn{C_{EV} = 50} and
#'   \eqn{\alpha = 1} it caps the EV state's mass at \eqn{C_{EV}} at about
#'   0.17. The M-step never steps below it, and a fit that ends within 1\% of
#'   it records \code{$kappa_at_floor = TRUE}. Observations below
#'   \eqn{C_{EV}} are not bounded: their \eqn{\kappa_i} never enters the
#'   likelihood, and bounding it would let the covariate values of rows the
#'   extreme-value state does not see truncate the scale coefficients (round
#'   15b; until then every row was bounded). \code{predict()} does not clamp
#'   them, and \code{\link{check_evinf}()} counts those outside the bounds.
#'   Ignored for \code{ev = "pareto"}.
#' @param kappa_ceiling For \code{evinf_family(ev = "gpd")} fits (round 15):
#'   the largest scale the extreme-value state may take, as a multiple of
#'   \eqn{C_{EV}}: every exceedance's \eqn{\kappa_i \le}
#'   \code{kappa_ceiling} \eqn{\times C_{EV}}. A number in
#'   \eqn{(1, \infty]}, default 1000; \code{Inf} disables it. As
#'   \eqn{\kappa \to \infty} with \eqn{\alpha / \kappa} held fixed, the
#'   generalized Pareto tends to a geometric (exponential) tail, which the
#'   \eqn{(\alpha, \kappa)} parametrisation reaches only as a limit. On a
#'   light tail, or with few exceedances, the likelihood keeps rising toward
#'   that limit, and without a ceiling the fit drifts there (both
#'   coefficients growing without bound) until \code{max.no.em.steps}. The
#'   ceiling stops it near the limit instead. Like the floor it binds on the
#'   exceedances only, and the M-step never steps above it. A fit that ends within
#'   1\% of it records \code{$kappa_at_ceiling = TRUE}; such a fit, or
#'   bootstrap replicate, is converged and usable, not degenerate: its EV
#'   tail is close to geometric. (A reparametrisation in
#'   \eqn{(\alpha / \kappa, 1 / \alpha)}, which contains the limit, is
#'   deferred.) Ignored for \code{ev = "pareto"}.
#' @param init.Alpha.NB Starting value for the negative-binomial dispersion.
#' @param init.C \code{NULL} or a starting value for \eqn{C_{EV}} within
#'   \code{c.lim}. \code{NULL} uses the median of the candidate set.
#' @param max.c.iter Maximum number of outer ECME iterations (each one re-profiles
#'   \eqn{C_{EV}} over the candidate grid) per phase (warm-up, convergence). Guards
#'   against the profile oscillating between two candidate values forever. If the
#'   convergence-phase loop hits this cap, the fit's \code{converge} is set to
#'   \code{FALSE} (see \code{$c_converged} to tell this apart from the EM inner
#'   loop not converging) and, for a full-sample fit, a \code{warning()} names the
#'   last two \eqn{C_{EV}} values visited. The warm-up phase is capped
#'   independently and recorded in \code{$c_warmup_capped} (with its own
#'   \code{warning()} for a full-sample fit); it does not affect \code{converge},
#'   since warm-up is a short exploratory phase and not settling there is not by
#'   itself a sign the fit failed.
#' @param alpha_pl_floor Floor for the fitted Pareto shape \eqn{\alpha_{PL}}
#'   (round9 0.1). Some observations' fitted \eqn{\alpha_{PL}} can collapse
#'   toward 0 (heaviest possible tail); several downstream quantities involve
#'   \eqn{\exp(1/\alpha_{PL})} or \eqn{1/\alpha_{PL}} and silently return
#'   \code{Inf} or an astronomically large finite number when that happens
#'   (\code{predict(type = "harmonic")}, \code{predict(type = "explog")}, the
#'   continuous-Pareto mixture quantile, and the \code{$fitted} tail
#'   summaries). Any fitted \eqn{\alpha_{PL}} below \code{alpha_pl_floor} is
#'   clamped to it before these calculations, with a \code{warning()} naming
#'   how many observations were clamped; the unclamped values are still what
#'   \code{glance()}'s \code{min_alpha_pl} and \code{print()}'s note report, so
#'   a collapsed EV shape stays visible.
#' @param n_starts Number of starting points for the full-sample fit (round10
#'   G.1, audit §5.10). \code{1} (the default) fits once from the default
#'   start, exactly as before this argument existed. With \code{n_starts >
#'   1}, that default start plus \code{n_starts - 1} perturbed starts each
#'   run through the EM (in parallel via \code{\link{evinf_pmap}}, seeded
#'   from \code{start_seed}), and the replicate with the highest final
#'   log-likelihood is kept -- the EM can land in different local optima
#'   depending on floating-point accumulation order, and multiple starts are
#'   the principled response. Every replicate's outcome is recorded in
#'   \code{object$starts}; bootstrap replicates warm-start from the winning
#'   solution, same as they would from a single-start fit. Under
#'   \code{c_search = "profile"} (the default) the default start runs the
#'   profile search, and the perturbed starts jitter the coefficients it
#'   found at the \eqn{C_{EV}} it chose and rerun the final fit from there,
#'   so every start begins at the profile's \eqn{C_{EV}}; under
#'   \code{"ascent"} each perturbed start also draws its starting
#'   \eqn{C_{EV}} from the candidate grid.
#' @param start_jitter Standard deviation of the \code{N(0, start_jitter^2)}
#'   perturbation applied to each component's starting coefficients for the
#'   \code{n_starts - 1} perturbed starts; their starting \eqn{C_{EV}} is
#'   drawn uniformly from the candidate grid instead. Unused when
#'   \code{n_starts <= 1}.
#' @param chunk_size Number of bootstrap replicates (or starts) handed to a
#'   worker at a time in \code{\link{evinf_pmap}} (round10 J.2, audit §5.11).
#'   \code{NULL} (the default) picks
#'   \code{max(1, ceiling(B / (4 * future::nbrOfWorkers())))} at dispatch time
#'   (\code{B} the number of replicates being dispatched) -- four chunks per
#'   worker, balancing per-task scheduling overhead (worse for \code{B} far
#'   larger than the worker count and \code{chunk_size = 1}) against a
#'   straggler chunk leaving workers idle near the end (worse for a
#'   \code{chunk_size} close to \code{B / nbrOfWorkers()}). Chunk size only
#'   changes how replicates are grouped for dispatch, never which
#'   \code{boot_id}s they draw (each replicate's L'Ecuyer stream comes from
#'   its position in the full sequence, not from the chunk it lands in), so
#'   bootstrap output is identical across chunk sizes for the same seed. Set
#'   explicitly to override, e.g. \code{1L} to restore the pre-J.2 default.
#' @param c_search How \eqn{C_{EV}} is searched for (round13d B1).
#'   \code{"profile"} (the default since round 13e) maximises the exact
#'   profile likelihood in \eqn{C_{EV}}. \code{"ascent"} is the ECME
#'   algorithm of Randahl and Vegelius (2024), and was the default before:
#'   EM steps at a fixed \eqn{C_{EV}} alternate with a grid update of
#'   \eqn{C_{EV}} that holds every other parameter fixed. This is coordinate
#'   ascent, and it can stop at a local optimum in \eqn{C_{EV}}. Between two
#'   observed values the likelihood is monotone in \eqn{C_{EV}}, so every
#'   local maximum is at an observed value and the profile is a sawtooth
#'   with its teeth there; searching the observed values is exact.
#'   \code{"profile"} works as follows. An
#'   ascent fit runs first, as a warm start. If that ascent started from the
#'   default starting values and failed (flagged degenerate, or not
#'   converged), it is run again from a short negative binomial GLM fit of the
#'   count block to the positive responses below the starting \eqn{C_{EV}},
#'   the better of the two is kept, and the fit records
#'   \code{$c_search_start = "glm"} (round 13j). The EM is then run to
#'   convergence at each of about \code{c_profile_n} quantile-spaced
#'   candidates, each started from the ascent estimates; those within 5
#'   log-likelihood units of the best, and their neighbours, are fitted a
#'   second time from the best of those fits, keeping the better fit at each
#'   candidate (the EM at a fixed \eqn{C_{EV}} can end at different maxima
#'   from different starts). Two cheap \emph{conditional} profiles then screen
#'   every candidate, one at the ascent estimates and one at the best coarse
#'   fit's (every other parameter held fixed), and the best
#'   \code{c_profile_refine} candidates of each are evaluated exactly too, in
#'   order away from the better of their two coarse neighbours, each started
#'   from the fit before it; so is the ascent's own \eqn{C_{EV}}. For an
#'   \code{evinf_family(ev = "gpd")} fit, so is the \eqn{C_{EV}} of the Pareto
#'   anchor (round 15): an ascent of the \code{ev = "pareto"} model, whose
#'   \eqn{C_{EV}} is fitted from its estimates with the scale free, so that
#'   the search never ends below the Pareto ascent. If the anchor's ascent
#'   fails, the search runs without it and the fit records
#'   \code{$pareto_anchor_failed = TRUE}; a \code{verbose} fit says so (round
#'   15b). These fixed-\eqn{C_{EV}} fits
#'   stop at \code{max.diff.par}; the best three are then re-fitted at
#'   \code{max.diff.par / 10}, each from its own fit, so that a near-tie
#'   between them is not decided by where each EM happened to stop. The full
#'   fit starts from the best point found. The candidates run in parallel through
#'   the active \pkg{future} plan, unless the ascent was quick (see
#'   \code{c_profile_parallel_min}). The exact profile is stored on the model
#'   (see \code{\link{c_profile}()}). Bootstrap replicates run the ascent
#'   from the full-sample estimates by default, not the whole search, to
#'   keep their cost bounded (see \code{c_boot_search}). With \code{n_starts > 1} the profile search runs from the default
#'   start; each perturbed start jitters the coefficients it found, at the
#'   \eqn{C_{EV}} it chose, and reruns its final fit (see \code{n_starts}).
#' @param c_profile_n Number of quantile-spaced candidates in the coarse grid
#'   of \code{c_search = "profile"}.
#' @param c_profile_refine How many of the best candidates of each
#'   conditional-profile screen \code{c_search = "profile"} evaluates
#'   exactly (round 13f; until then, how many of the best coarse candidates
#'   it refined around).
#' @param c_profile_maxit The most EM steps a fit inside the
#'   \code{c_search = "profile"} search takes (round 13f); the final fit
#'   keeps \code{max.no.em.steps}. A fit stopped by this cap has a
#'   log-likelihood that is a lower bound on the profile at its candidate
#'   (the EM is monotone) and is flagged \code{capped} in the stored profile
#'   (\code{\link{c_profile}()}). A capped fit within one log-likelihood unit
#'   of the best is continued to convergence before the best is selected.
#' @param c_profile_abandon Early abandonment of fits inside the
#'   \code{c_search = "profile"} search (round 13f). After 20 EM steps, a
#'   fit more than \code{c_profile_abandon} log-likelihood units below the
#'   best value of the search's previous stage, whose last 5 steps together
#'   closed less than 1\% of that gap, is stopped and flagged
#'   \code{abandoned} in the stored profile. Its log-likelihood is a lower
#'   bound. \code{Inf} never abandons.
#' @param c_boot_search How a bootstrap replicate searches for
#'   \eqn{C_{EV}} under \code{c_search = "profile"}. \code{"ascent"} (the
#'   default since round 13f) runs the coordinate ascent in each replicate,
#'   warm-started at the full-sample estimates, so at the full-sample profile
#'   maximum of \eqn{C_{EV}}, and searching the whole full-sample
#'   \code{c.lim}. \code{"window"} instead profiles the candidates in a
#'   window around the full-sample \eqn{C_{EV}} (see
#'   \code{c_profile_window}), each fit warm-started from the full-sample
#'   estimates, and keeps the replicate's final fit inside that window. In
#'   round 13e's comparison on \code{hks} (300 replicates) the window barely
#'   changed the bootstrap interval widths but took 20 to 50 minutes,
#'   against 2.6 minutes for the ascent, whose \eqn{C_{EV}} spread (147 to
#'   209) was as wide as a window of 5 candidates or wider. Under
#'   \code{c_search = "ascent"} every replicate uses the ascent and this
#'   argument is unused.
#' @param c_profile_parallel_min Under \code{c_search = "profile"}, the
#'   full-sample search runs sequentially, whatever the \pkg{future} plan,
#'   when its warm-start ascent fit was quick (round 13g): its fits are then
#'   too cheap for parallel workers to pay off (on a 100-row data set, 10
#'   workers were slower than one). \code{"auto"} (the default since round
#'   13h) calls the ascent quick when it took less than 15 times the plan's
#'   overhead per future, measured once per session and plan (in 50-100 ms
#'   on a multisession plan), so the choice does not depend on how fast the
#'   machine is. A number is a fixed threshold in seconds (0.05 was the
#'   default in round 13g); \code{0} always uses the plan and \code{Inf}
#'   never does. A plan with one worker always runs the search sequentially.
#'   The fits use no random numbers, so the result is the same either way.
#' @param c_profile_window The bootstrap window of \code{c_boot_search =
#'   "window"}: the number of candidates either side of the full-sample
#'   \eqn{C_{EV}} (default 3). It counts candidate \emph{positions}, so its
#'   span in counts depends on how densely the observed values lie near
#'   \eqn{C_{EV}}. Each replicate's window is stored as \code{$c_window} on
#'   the replicate.
#' @param alpha_floor,coef_limit Thresholds for flagging a bootstrap replicate
#'   as \emph{degenerate} (\code{$degenerate}, \code{$degenerate_reason}), so it
#'   is excluded from bootstrap summaries by default (see
#'   \code{exclude_degenerate}) and counted in \code{glance()} /
#'   \code{failed_bootstraps()}. A replicate is degenerate if (in this order):
#'   its EM did not converge; any fitted coefficient in a linear predictor
#'   (\code{Beta.*}) or the negative-binomial dispersion is non-finite or
#'   exceeds \code{coef_limit} in absolute value; or its smallest fitted Pareto
#'   shape is non-finite or below \code{alpha_floor}. \code{alpha_floor}
#'   (default \code{0.001}) is deliberately low --- it catches an outright tail
#'   collapse (shape near 0), not a merely heavy tail. \code{coef_limit}
#'   (default \code{50}) is on the linear-predictor scale, where \code{50} is
#'   already extreme.
#'
#' @details When \code{c.lim = NULL}, \code{evzinb()} / \code{evinb()} choose a
#'   range from the data with \code{\link{evinf_c_lim_default}()}: from the
#'   median of the positive response values up to the largest observed value
#'   below the 10th-largest observation. The chosen range is printed with a
#'   message and stored in \code{object$control$c.lim}. Before round 13e the
#'   range started at the 90th (or 75th) percentile; see
#'   \code{\link{evinf_c_lim_legacy}()} for that rule and for how to reproduce
#'   earlier fits.
#'
#' @return A list of class \code{"evinf_control"}.
#' @export
#'
#' @examples
#' evinf_control(max.no.em.steps = 300, c.lim = c(20, 500))
evinf_control <- function(
  max.diff.par = 1e-3,
  max.no.em.steps = 500,
  max.no.em.steps.warmup = 5,
  c.lim = NULL,
  prune.c.range = FALSE,
  max.upd.par.zc.multinomial = 0.5,
  max.upd.par.pl.multinomial = 0.5,
  max.upd.par.nb = 0.5,
  max.upd.par.pl = 0.5,
  no.m.bfgs.steps.multinomial = 3,
  no.m.bfgs.steps.nb = 3,
  no.m.bfgs.steps.pl = 3,
  pdf.pl.type = c("exact", "approx"),
  eta.int = c(-1, 1),
  init.Beta.multinom.ZC = NULL,
  init.Beta.multinom.PL = NULL,
  init.Beta.NB = NULL,
  init.Beta.PL = NULL,
  init.Beta.Scale = NULL,
  init.Alpha.NB = 0.01,
  init.C = NULL,
  alpha_floor = 0.001,
  coef_limit = 50,
  max.c.iter = 50,
  alpha_pl_floor = 0.01,
  n_starts = 1L,
  start_jitter = 0.5,
  chunk_size = NULL,
  c_search = c("profile", "ascent"),
  c_profile_n = 15L,
  c_profile_refine = 5L,
  c_profile_maxit = 100L,
  c_profile_abandon = 10,
  c_profile_window = 3L,
  c_boot_search = c("ascent", "window"),
  c_profile_parallel_min = "auto",
  convergence = c("param_abs", "loglik_rel"),
  loglik_rel_tol = 1e-8,
  scaled_every = 100L,
  scaled_tol = 0.01,
  kappa_floor = 0.1,
  kappa_ceiling = 1e3
) {
  pdf.pl.type <- match.arg(pdf.pl.type, c("exact", "approx"))
  convergence <- match.arg(convergence)
  c_search <- match.arg(c_search)
  c_boot_search <- match.arg(c_boot_search)
  control <- list(
    max.diff.par = max.diff.par,
    max.no.em.steps = max.no.em.steps,
    max.no.em.steps.warmup = max.no.em.steps.warmup,
    c.lim = c.lim,
    prune.c.range = prune.c.range,
    max.upd.par.zc.multinomial = max.upd.par.zc.multinomial,
    max.upd.par.pl.multinomial = max.upd.par.pl.multinomial,
    max.upd.par.nb = max.upd.par.nb,
    max.upd.par.pl = max.upd.par.pl,
    no.m.bfgs.steps.multinomial = no.m.bfgs.steps.multinomial,
    no.m.bfgs.steps.nb = no.m.bfgs.steps.nb,
    no.m.bfgs.steps.pl = no.m.bfgs.steps.pl,
    pdf.pl.type = pdf.pl.type,
    eta.int = eta.int,
    init.Beta.multinom.ZC = init.Beta.multinom.ZC,
    init.Beta.multinom.PL = init.Beta.multinom.PL,
    init.Beta.NB = init.Beta.NB,
    init.Beta.PL = init.Beta.PL,
    init.Beta.Scale = init.Beta.Scale,
    init.Alpha.NB = init.Alpha.NB,
    init.C = init.C,
    alpha_floor = alpha_floor,
    coef_limit = coef_limit,
    max.c.iter = max.c.iter,
    alpha_pl_floor = alpha_pl_floor,
    n_starts = n_starts,
    start_jitter = start_jitter,
    chunk_size = chunk_size,
    c_search = c_search,
    c_profile_n = c_profile_n,
    c_profile_refine = c_profile_refine,
    c_profile_maxit = c_profile_maxit,
    c_profile_abandon = c_profile_abandon,
    c_profile_window = c_profile_window,
    c_boot_search = c_boot_search,
    c_profile_parallel_min = c_profile_parallel_min,
    convergence = convergence,
    loglik_rel_tol = loglik_rel_tol,
    scaled_every = scaled_every,
    scaled_tol = scaled_tol,
    kappa_floor = kappa_floor,
    kappa_ceiling = kappa_ceiling
  )
  validate_evinf_control(control)
}

# The names evinf_control() accepts, i.e. the tuning arguments that evzinb() /
# evinb() still take individually (deprecated) for backwards compatibility.
evinf_control_args <- function() {
  setdiff(names(formals(evinf_control)), "")
}

validate_evinf_control <- function(control) {
  # Default any element added after this control object was created (e.g. one
  # restored from a model fitted with an older evinf).
  if (is.null(control$alpha_floor)) {
    control$alpha_floor <- 0.001
  }
  if (is.null(control$coef_limit)) {
    control$coef_limit <- 50
  }
  if (is.null(control$max.c.iter)) {
    control$max.c.iter <- 50
  }
  if (is.null(control$alpha_pl_floor)) {
    control$alpha_pl_floor <- 0.01
  }
  # round10 G.1: default a control object saved before n_starts/start_jitter
  # existed to the single-start behaviour, unchanged.
  if (is.null(control$n_starts)) {
    control$n_starts <- 1L
  }
  if (is.null(control$start_jitter)) {
    control$start_jitter <- 0.5
  }
  # round13d B1: a control object saved before c_search existed keeps the
  # coordinate-ascent search it was fitted with.
  if (is.null(control$c_search)) {
    control$c_search <- "ascent"
  }
  if (is.null(control$c_profile_n)) {
    control$c_profile_n <- 15L
  }
  if (is.null(control$c_profile_refine)) {
    control$c_profile_refine <- 5L
  }
  if (is.null(control$c_profile_maxit)) {
    control$c_profile_maxit <- 100L
  }
  if (is.null(control$c_profile_abandon)) {
    control$c_profile_abandon <- 10
  }
  ab <- control$c_profile_abandon
  if (!is.numeric(ab) || length(ab) != 1L || is.na(ab) || ab <= 0) {
    stop("evinf_control(): `c_profile_abandon` must be a single positive number ",
         "(Inf never abandons).", call. = FALSE)
  }
  if (is.null(control$c_profile_window)) {
    control$c_profile_window <- 3L
  }
  # round13j B: a control object saved before the convergence rule existed
  # keeps the rule it was fitted with (and its own max.diff.par, 0.01 by
  # default then).
  if (is.null(control$convergence)) {
    control$convergence <- "param_abs"
    control$scaled_every <- control$scaled_every %||% 0L
  }
  if (is.null(control$scaled_every)) {
    control$scaled_every <- 100L
  }
  se <- control$scaled_every
  if (!is.numeric(se) || length(se) != 1L || !is.finite(se) || se < 0 || se != round(se)) {
    stop("evinf_control(): `scaled_every` must be a single integer >= 0 (0 turns ",
         "the fallback off).", call. = FALSE)
  }
  control$scaled_every <- as.integer(se)
  if (is.null(control$scaled_tol)) {
    control$scaled_tol <- 0.01
  }
  if (!(is.character(control$convergence) && length(control$convergence) == 1L &&
        control$convergence %in% c("param_abs", "loglik_rel"))) {
    stop("evinf_control(): `convergence` must be \"param_abs\" or \"loglik_rel\".",
         call. = FALSE)
  }
  if (is.null(control$loglik_rel_tol)) {
    control$loglik_rel_tol <- 1e-8
  }
  # round13g C1: speed only, so a control object saved without it takes the
  # default ("auto" since round13h C2).
  if (is.null(control$c_profile_parallel_min)) {
    control$c_profile_parallel_min <- "auto"
  }
  pm <- control$c_profile_parallel_min
  if (!identical(pm, "auto") &&
      (!is.numeric(pm) || length(pm) != 1L || is.na(pm) || pm < 0)) {
    stop("evinf_control(): `c_profile_parallel_min` must be \"auto\" or a ",
         "single number >= 0 (seconds; Inf never uses the plan).", call. = FALSE)
  }
  # round13e B3: a control object saved before c_boot_search existed (round
  # 13d) keeps the window search its replicates used; the default of a new
  # one is "ascent" since round13f B1.
  if (is.null(control$c_boot_search)) {
    control$c_boot_search <- "window"
  }
  if (!(is.character(control$c_boot_search) && length(control$c_boot_search) == 1L &&
        control$c_boot_search %in% c("window", "ascent"))) {
    stop("evinf_control(): `c_boot_search` must be \"window\" or \"ascent\".",
         call. = FALSE)
  }
  if (!(is.character(control$c_search) && length(control$c_search) == 1L &&
        control$c_search %in% c("ascent", "profile"))) {
    stop("evinf_control(): `c_search` must be \"ascent\" or \"profile\".",
         call. = FALSE)
  }
  for (nm in c("c_profile_n", "c_profile_refine", "c_profile_maxit",
               "c_profile_window")) {
    v <- control[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != round(v)) {
      stop("evinf_control(): `", nm, "` must be a single positive integer.",
           call. = FALSE)
    }
    control[[nm]] <- as.integer(v)
  }
  if (control$c_profile_n < 3L) {
    stop("evinf_control(): `c_profile_n` must be at least 3.", call. = FALSE)
  }
  # round10 J.2: NULL (the default, "auto") is left as-is, including for a
  # control object saved before this argument existed -- only an explicit,
  # invalid override is rejected.
  if (!is.null(control$chunk_size)) {
    cs <- control$chunk_size
    if (!is.numeric(cs) || length(cs) != 1L || !is.finite(cs) || cs < 1 ||
        cs != round(cs)) {
      stop("evinf_control(): `chunk_size` must be NULL or a single positive integer.",
           call. = FALSE)
    }
    control$chunk_size <- as.integer(cs)
  }
  pos_scalar <- c(
    "max.diff.par", "max.no.em.steps", "max.no.em.steps.warmup",
    "max.upd.par.zc.multinomial", "max.upd.par.pl.multinomial",
    "max.upd.par.nb", "max.upd.par.pl", "no.m.bfgs.steps.multinomial",
    "no.m.bfgs.steps.nb", "no.m.bfgs.steps.pl", "init.Alpha.NB", "alpha_floor",
    "coef_limit", "max.c.iter", "alpha_pl_floor", "n_starts", "start_jitter",
    "loglik_rel_tol", "scaled_tol"
  )
  for (nm in pos_scalar) {
    v <- control[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0) {
      stop("evinf_control(): `", nm, "` must be a single positive number.",
           call. = FALSE)
    }
  }
  if (control$max.c.iter != round(control$max.c.iter)) {
    stop("evinf_control(): `max.c.iter` must be a positive integer.", call. = FALSE)
  }
  if (control$n_starts != round(control$n_starts)) {
    stop("evinf_control(): `n_starts` must be a positive integer.", call. = FALSE)
  }

  if (!is.null(control$c.lim)) {
    cl <- control$c.lim
    if (!is.numeric(cl) || length(cl) != 2L || anyNA(cl) || cl[1] <= 0 ||
        cl[2] <= cl[1]) {
      stop("evinf_control(): `c.lim` must be NULL or a length-2 numeric with ",
           "0 < c.lim[1] < c.lim[2].", call. = FALSE)
    }
  }

  if (!identical(control$prune.c.range, FALSE)) {
    p <- control$prune.c.range
    if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 0 || p >= 1) {
      stop("evinf_control(): `prune.c.range` must be FALSE or a number in [0, 1).",
           call. = FALSE)
    }
  }

  if (!is.numeric(control$eta.int) || length(control$eta.int) != 2L ||
      control$eta.int[2] <= control$eta.int[1]) {
    stop("evinf_control(): `eta.int` must be an increasing length-2 numeric.",
         call. = FALSE)
  }

  if (!is.null(control$init.C) &&
      (!is.numeric(control$init.C) || length(control$init.C) != 1L ||
       !is.finite(control$init.C) || control$init.C <= 0)) {
    stop("evinf_control(): `init.C` must be NULL or a single positive number.",
         call. = FALSE)
  }

  # round14 A4: a control object saved before 1.1.0 gets the default floor.
  if (is.null(control$kappa_floor)) {
    control$kappa_floor <- 0.1
  }
  kf <- control$kappa_floor
  if (!is.numeric(kf) || length(kf) != 1L || is.na(kf) || kf <= 0 || kf > 1) {
    stop("evinf_control(): `kappa_floor` must be a single number in (0, 1].",
         call. = FALSE)
  }
  # round15 0.3: likewise the ceiling.
  if (is.null(control$kappa_ceiling)) {
    control$kappa_ceiling <- 1e3
  }
  kc <- control$kappa_ceiling
  if (!is.numeric(kc) || length(kc) != 1L || is.na(kc) || kc <= 1) {
    stop("evinf_control(): `kappa_ceiling` must be a single number in (1, Inf].",
         call. = FALSE)
  }

  for (nm in c("init.Beta.multinom.ZC", "init.Beta.multinom.PL",
               "init.Beta.NB", "init.Beta.PL", "init.Beta.Scale")) {
    v <- control[[nm]]
    if (!is.null(v) && (!is.numeric(v) || anyNA(v))) {
      stop("evinf_control(): `", nm, "` must be NULL or a numeric vector.",
           call. = FALSE)
    }
  }

  if (!control$pdf.pl.type %in% c("approx", "exact")) {
    stop("evinf_control(): `pdf.pl.type` must be \"approx\" or \"exact\".",
         call. = FALSE)
  }

  class(control) <- "evinf_control"
  control
}

# Merge any deprecated individual arguments the user passed to evzinb()/evinb()
# into the control object, warning once, then re-validate.
resolve_evinf_control <- function(control, call, env, fn = "evzinb") {
  if (!inherits(control, "evinf_control")) {
    stop("`control` must be created with evinf_control().", call. = FALSE)
  }
  supplied <- intersect(evinf_control_args(), names(call))
  for (a in supplied) {
    control[[a]] <- get(a, envir = env, inherits = FALSE)
  }
  if (length(supplied)) {
    warning(
      "The following arguments of ", fn,
      "() are deprecated; pass them through `control = evinf_control()`: ",
      paste(supplied, collapse = ", "), ".",
      call. = FALSE
    )
  }
  validate_evinf_control(control)
}

#' Data-driven candidate ranges for C_EV
#'
#' \code{evinf_c_lim_default()} is the candidate range for \eqn{C_{EV}} that
#' \code{\link{evzinb}()} and \code{\link{evinb}()} search when
#' \code{evinf_control(c.lim = NULL)}, the default. \code{evinf_c_lim_legacy()}
#' is the rule used before round 13e. It reproduces that rule's candidate
#' \emph{range}, not earlier fits bit-for-bit (see below).
#'
#' \code{evinf_c_lim_default()} runs from the median of the positive
#' response values (the smallest observed value at or above it) up to the
#' largest observed value below the 10th-largest observation, so at least 10
#' observations lie above every candidate. It is close to the package's
#' original behaviour, which searched every unique value. When that range
#' holds fewer than two observed values (very small or almost constant
#' data), the legacy rule is used instead.
#'
#' \code{evinf_c_lim_legacy()} starts at the 90th percentile of the positive
#' response values (rounded down to an observed value) and ends at the
#' third-largest unique value; if fewer than 10 unique positive values lie in
#' that range, the lower bound drops to the 75th percentile.
#'
#' @section Reproducing fits from before round 13e:
#' Round 13e changed two defaults at once: the \eqn{C_{EV}} search
#' (\code{c_search = "profile"} instead of \code{"ascent"}) and this range.
#' Round 13j changed the default tolerance \code{max.diff.par} from 0.01 to
#' 0.001. To come close to an earlier default fit, restore all three:
#' \preformatted{
#' y <- model.response(model.frame(y ~ x1 + x2 + x3, sim_evzinb))
#' evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
#'        control = evinf_control(c_search = "ascent",
#'                                c.lim = evinf_c_lim_legacy(y),
#'                                max.diff.par = 0.01))
#' }
#' \code{y} must be the response of the rows the model uses, that is, after
#' rows with a missing value in any model variable are dropped (as
#' \code{model.frame()} does above).
#'
#' This reproduces the old candidate range and search, not the old fits
#' bit-for-bit: round 13j also changed the direction of the EM's line search
#' (when a block's Newton step lowers the log-likelihood, the search now runs
#' along that whole step rather than its last sub-step), which moves most
#' fits in their last digits and some, such as an ascent in a narrow
#' \code{c.lim}, by more. Bootstrap replicates use the same resamples for
#' the same \code{boot_seed}.
#'
#' @param y The response vector.
#' @return A numeric vector of length 2, the lower and upper end of the range.
#' @seealso \code{\link{evinf_control}()}
#' @export
#'
#' @examples
#' data(sim_evzinb)
#' evinf_c_lim_default(sim_evzinb$y)
#' evinf_c_lim_legacy(sim_evzinb$y)
evinf_c_lim_default <- function(y) {
  y <- as.numeric(y)
  y <- y[is.finite(y)]
  pos <- y[y > 0]
  uy <- sort(unique(y))
  if (length(pos)) {
    lo <- min(uy[uy >= stats::quantile(pos, 0.5, names = FALSE)])
    tenth <- sort(y, decreasing = TRUE)[min(10L, length(y))]
    below <- uy[uy < tenth]
    if (length(below) && max(below) > lo) {
      return(c(lo, max(below)))
    }
  }
  evinf_c_lim_legacy(y)
}

#' @rdname evinf_c_lim_default
#' @export
evinf_c_lim_legacy <- function(y) {
  y <- as.numeric(y)
  y <- y[is.finite(y)]
  pos <- y[y > 0]
  uniq_pos <- sort(unique(pos))
  uniq_y <- sort(unique(y))

  pick_lower <- function(q) {
    thr <- stats::quantile(pos, q, names = FALSE)
    below <- uniq_pos[uniq_pos <= thr]
    if (length(below)) max(below) else min(uniq_pos)
  }

  lower <- pick_lower(0.9)
  upper <- if (length(uniq_y) >= 3L) uniq_y[length(uniq_y) - 2L] else max(uniq_y)
  if (upper <= lower) {
    upper <- max(uniq_y)
  }
  in_range <- uniq_pos[uniq_pos >= lower & uniq_pos <= upper]
  if (length(in_range) < 10L) {
    lower <- pick_lower(0.75)
  }
  c(lower, upper)
}

# Resolve NULL c.lim / init.C against the response, message once, flag the default.
evinf_resolve_c <- function(control, y) {
  if (is.null(control$c.lim)) {
    # round13e B2: one rule for both searches (evinf_c_lim_legacy() is the
    # pre-13e rule).
    control$c.lim <- evinf_c_lim_default(y)
    control$c_lim_default <- TRUE
    message(
      "evinf: using a data-driven candidate range for C_EV: [",
      control$c.lim[1], ", ", control$c.lim[2],
      "]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override."
    )
  } else {
    control$c_lim_default <- FALSE
  }
  if (is.null(control$init.C)) {
    cand <- sort(unique(y[is.finite(y)]))
    cand <- cand[cand >= control$c.lim[1] & cand <= control$c.lim[2]]
    control$init.C <- if (length(cand)) {
      cand[which.min(abs(cand - stats::median(cand)))]
    } else {
      mean(control$c.lim)
    }
  }
  control
}

#' @export
print.evinf_control <- function(x, ...) {
  cat("<evinf_control>\n")
  show <- c("max.diff.par", "convergence", "max.no.em.steps", "max.no.em.steps.warmup",
            "c.lim", "prune.c.range", "pdf.pl.type", "init.Alpha.NB", "init.C",
            "c_search")
  for (nm in show) {
    v <- x[[nm]]
    cat(sprintf("  %-24s %s\n", nm,
                if (is.null(v)) "NULL (data-driven)" else paste(v, collapse = ", ")))
  }
  invisible(x)
}
