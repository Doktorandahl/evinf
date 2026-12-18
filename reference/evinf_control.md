# Control settings for evzinb() / evinb()

Bundles the ~20 tuning arguments of the EM fitting routine into a single
object, in the style of
[`stats::glm.control()`](https://rdrr.io/r/stats/glm.control.html) or
[`pscl::zeroinfl.control()`](https://rdrr.io/pkg/pscl/man/zeroinfl.control.html).
Pass the result as the `control` argument of [`evzinb()`](evzinb.md) /
[`evinb()`](evinb.md).

## Usage

``` r
evinf_control(
  max.diff.par = 0.001,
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
  loglik_rel_tol = 1e-08,
  scaled_every = 100L,
  scaled_tol = 0.01,
  kappa_floor = 0.1,
  kappa_ceiling = 1000
)
```

## Arguments

- max.diff.par:

  EM convergence tolerance: the algorithm has converged when the maximum
  absolute change in the parameter estimates falls below this (see also
  `convergence`). The default is `1e-3` since round 13j; it was `0.01`
  before. With `0.01`, bootstrap replicates, which start at the
  full-sample estimates, stopped before they had moved far enough: in a
  simulation with 100 data sets of 1000 observations, the bootstrap
  standard deviations of the zero- and extreme-value-state coefficients
  were 76-92% of their sampling standard deviations, and the shortfall
  grew with the sample size (65-79% at n = 3000), because a fixed
  absolute change is a larger share of a smaller standard error. At
  `1e-3`, replicates recover 96-99% of the spread of replicates
  converged to `1e-4`, at 2.4–2.9 times the bootstrap time and 1.3–1.45
  times the full-sample time of `0.01`. `max.diff.par = 0.01` restores
  the old rule. The EM log-likelihood can have close local optima; a
  tighter tolerance reduces (without eliminating) the chance that two
  future backends run with the same `boot_seed` settle in different ones
  (see the **Reproducibility** section of `?`[`evzinb`](evzinb.md)).

- max.no.em.steps:

  Maximum number of EM steps.

- max.no.em.steps.warmup:

  Number of EM steps in each warm-up round.

- c.lim:

  `NULL` or a numeric vector of length 2. The candidate set for
  \\C\_{EV}\\ is the unique observed response values within this range.
  `NULL` (the default) uses a data-driven range (see Details).

- prune.c.range:

  `FALSE`, or a number in \\0, 1): thin the candidate set to about
  `length(c.lim) * (1 - prune.c.range)` values.

- max.upd.par.zc.multinomial, max.upd.par.pl.multinomial,
  max.upd.par.nb, max.upd.par.pl:

  Maximum parameter-change step sizes for the zero-inflation,
  extreme-value inflation, count and Pareto components.

- no.m.bfgs.steps.multinomial, no.m.bfgs.steps.nb, no.m.bfgs.steps.pl:

  Number of BFGS steps per M-step for the multinomial, count and Pareto
  blocks.

- pdf.pl.type:

  Which Pareto-block derivatives the M-step uses for \\\beta\_{PL}\\:
  `"exact"` (the default since evinf 1.1.0) uses the gradient/Hessian of
  the *discretised* Pareto log-pmf that the likelihood itself always
  uses; `"approx"` (the default before) uses the gradient/Hessian of the
  *continuous* Pareto log-density. This only changes the Newton step
  taken each M-step, not what is being maximised, but `"approx"`'s steps
  aim at the continuous MLE, so its fits stop short of the discrete one:
  in simulation they reach a slightly lower log-likelihood and add about
  +0.02 to the upward small-sample bias of the Pareto intercept (round
  13j, Part D). `"approx"` is kept to reproduce earlier fits.

- eta.int:

  Interval for the eta line search, a numeric vector of length 2.

- init.Beta.multinom.ZC, init.Beta.multinom.PL, init.Beta.NB,
  init.Beta.PL, init.Beta.Scale:

  Optional starting values for the component coefficient vectors (`NULL`
  starts at zero). `init.Beta.Scale` is the scale block of an
  `evinf_family(ev = "gpd")` fit (round 14), whose zero start is the
  Pareto model; it is ignored for `ev = "pareto"`.

- init.Alpha.NB:

  Starting value for the negative-binomial dispersion.

- init.C:

  `NULL` or a starting value for \\C\_{EV}\\ within `c.lim`. `NULL` uses
  the median of the candidate set.

- alpha_floor, coef_limit:

  Thresholds for flagging a bootstrap replicate as *degenerate*
  (`$degenerate`, `$degenerate_reason`), so it is excluded from
  bootstrap summaries by default (see `exclude_degenerate`) and counted
  in [`glance()`](https://generics.r-lib.org/reference/glance.html) /
  [`failed_bootstraps()`](failed_bootstraps.md). A replicate is
  degenerate if (in this order): its EM did not converge; any fitted
  coefficient in a linear predictor (`Beta.*`) or the negative-binomial
  dispersion is non-finite or exceeds `coef_limit` in absolute value; or
  its smallest fitted Pareto shape is non-finite or below `alpha_floor`.
  `alpha_floor` (default `0.001`) is deliberately low — it catches an
  outright tail collapse (shape near 0), not a merely heavy tail.
  `coef_limit` (default `50`) is on the linear-predictor scale, where
  `50` is already extreme.

- max.c.iter:

  Maximum number of outer ECME iterations (each one re-profiles
  \\C\_{EV}\\ over the candidate grid) per phase (warm-up, convergence).
  Guards against the profile oscillating between two candidate values
  forever. If the convergence-phase loop hits this cap, the fit's
  `converge` is set to `FALSE` (see `$c_converged` to tell this apart
  from the EM inner loop not converging) and, for a full-sample fit, a
  [`warning()`](https://rdrr.io/r/base/warning.html) names the last two
  \\C\_{EV}\\ values visited. The warm-up phase is capped independently
  and recorded in `$c_warmup_capped` (with its own
  [`warning()`](https://rdrr.io/r/base/warning.html) for a full-sample
  fit); it does not affect `converge`, since warm-up is a short
  exploratory phase and not settling there is not by itself a sign the
  fit failed.

- alpha_pl_floor:

  Floor for the fitted Pareto shape \\\alpha\_{PL}\\ (round9 0.1). Some
  observations' fitted \\\alpha\_{PL}\\ can collapse toward 0 (heaviest
  possible tail); several downstream quantities involve
  \\\exp(1/\alpha\_{PL})\\ or \\1/\alpha\_{PL}\\ and silently return
  `Inf` or an astronomically large finite number when that happens
  (`predict(type = "harmonic")`, `predict(type = "explog")`, the
  continuous-Pareto mixture quantile, and the `$fitted` tail summaries).
  Any fitted \\\alpha\_{PL}\\ below `alpha_pl_floor` is clamped to it
  before these calculations, with a
  [`warning()`](https://rdrr.io/r/base/warning.html) naming how many
  observations were clamped; the unclamped values are still what
  [`glance()`](https://generics.r-lib.org/reference/glance.html)'s
  `min_alpha_pl` and [`print()`](https://rdrr.io/r/base/print.html)'s
  note report, so a collapsed EV shape stays visible.

- n_starts:

  Number of starting points for the full-sample fit (round10 G.1, audit
  §5.10). `1` (the default) fits once from the default start, exactly as
  before this argument existed. With `n_starts > 1`, that default start
  plus `n_starts - 1` perturbed starts each run through the EM (in
  parallel via [`evinf_pmap`](evinf_pmap.md), seeded from `start_seed`),
  and the replicate with the highest final log-likelihood is kept – the
  EM can land in different local optima depending on floating-point
  accumulation order, and multiple starts are the principled response.
  Every replicate's outcome is recorded in `object$starts`; bootstrap
  replicates warm-start from the winning solution, same as they would
  from a single-start fit. Under `c_search = "profile"` (the default)
  the default start runs the profile search, and the perturbed starts
  jitter the coefficients it found at the \\C\_{EV}\\ it chose and rerun
  the final fit from there, so every start begins at the profile's
  \\C\_{EV}\\; under `"ascent"` each perturbed start also draws its
  starting \\C\_{EV}\\ from the candidate grid.

- start_jitter:

  Standard deviation of the `N(0, start_jitter^2)` perturbation applied
  to each component's starting coefficients for the `n_starts - 1`
  perturbed starts; their starting \\C\_{EV}\\ is drawn uniformly from
  the candidate grid instead. Unused when `n_starts <= 1`.

- chunk_size:

  Number of bootstrap replicates (or starts) handed to a worker at a
  time in [`evinf_pmap`](evinf_pmap.md) (round10 J.2, audit §5.11).
  `NULL` (the default) picks
  `max(1, ceiling(B / (4 * future::nbrOfWorkers())))` at dispatch time
  (`B` the number of replicates being dispatched) – four chunks per
  worker, balancing per-task scheduling overhead (worse for `B` far
  larger than the worker count and `chunk_size = 1`) against a straggler
  chunk leaving workers idle near the end (worse for a `chunk_size`
  close to `B / nbrOfWorkers()`). Chunk size only changes how replicates
  are grouped for dispatch, never which `boot_id`s they draw (each
  replicate's L'Ecuyer stream comes from its position in the full
  sequence, not from the chunk it lands in), so bootstrap output is
  identical across chunk sizes for the same seed. Set explicitly to
  override, e.g. `1L` to restore the pre-J.2 default.

- c_search:

  How \\C\_{EV}\\ is searched for (round13d B1). `"profile"` (the
  default since round 13e) maximises the exact profile likelihood in
  \\C\_{EV}\\. `"ascent"` is the ECME algorithm of Randahl and Vegelius
  (2024), and was the default before: EM steps at a fixed \\C\_{EV}\\
  alternate with a grid update of \\C\_{EV}\\ that holds every other
  parameter fixed. This is coordinate ascent, and it can stop at a local
  optimum in \\C\_{EV}\\. Between two observed values the likelihood is
  monotone in \\C\_{EV}\\, so every local maximum is at an observed
  value and the profile is a sawtooth with its teeth there; searching
  the observed values is exact. `"profile"` works as follows. An ascent
  fit runs first, as a warm start. If that ascent started from the
  default starting values and failed (flagged degenerate, or not
  converged), it is run again from a short negative binomial GLM fit of
  the count block to the positive responses below the starting
  \\C\_{EV}\\, the better of the two is kept, and the fit records
  `$c_search_start = "glm"` (round 13j). The EM is then run to
  convergence at each of about `c_profile_n` quantile-spaced candidates,
  each started from the ascent estimates; those within 5 log-likelihood
  units of the best, and their neighbours, are fitted a second time from
  the best of those fits, keeping the better fit at each candidate (the
  EM at a fixed \\C\_{EV}\\ can end at different maxima from different
  starts). Two cheap *conditional* profiles then screen every candidate,
  one at the ascent estimates and one at the best coarse fit's (every
  other parameter held fixed), and the best `c_profile_refine`
  candidates of each are evaluated exactly too, in order away from the
  better of their two coarse neighbours, each started from the fit
  before it; so is the ascent's own \\C\_{EV}\\. For an
  `evinf_family(ev = "gpd")` fit, so is the \\C\_{EV}\\ of the Pareto
  anchor (round 15): an ascent of the `ev = "pareto"` model, whose
  \\C\_{EV}\\ is fitted from its estimates with the scale free, so that
  the search never ends below the Pareto ascent. If the anchor's ascent
  fails, the search runs without it and the fit records
  `$pareto_anchor_failed = TRUE`; a `verbose` fit says so (round 15b).
  These fixed-\\C\_{EV}\\ fits stop at `max.diff.par`; the best three
  are then re-fitted at `max.diff.par / 10`, each from its own fit, so
  that a near-tie between them is not decided by where each EM happened
  to stop. The full fit starts from the best point found. The candidates
  run in parallel through the active future plan, unless the ascent was
  quick (see `c_profile_parallel_min`). The exact profile is stored on
  the model (see [`c_profile()`](c_profile.md)). Bootstrap replicates
  run the ascent from the full-sample estimates by default, not the
  whole search, to keep their cost bounded (see `c_boot_search`). With
  `n_starts > 1` the profile search runs from the default start; each
  perturbed start jitters the coefficients it found, at the \\C\_{EV}\\
  it chose, and reruns its final fit (see `n_starts`).

- c_profile_n:

  Number of quantile-spaced candidates in the coarse grid of
  `c_search = "profile"`.

- c_profile_refine:

  How many of the best candidates of each conditional-profile screen
  `c_search = "profile"` evaluates exactly (round 13f; until then, how
  many of the best coarse candidates it refined around).

- c_profile_maxit:

  The most EM steps a fit inside the `c_search = "profile"` search takes
  (round 13f); the final fit keeps `max.no.em.steps`. A fit stopped by
  this cap has a log-likelihood that is a lower bound on the profile at
  its candidate (the EM is monotone) and is flagged `capped` in the
  stored profile ([`c_profile()`](c_profile.md)). A capped fit within
  one log-likelihood unit of the best is continued to convergence before
  the best is selected.

- c_profile_abandon:

  Early abandonment of fits inside the `c_search = "profile"` search
  (round 13f). After 20 EM steps, a fit more than `c_profile_abandon`
  log-likelihood units below the best value of the search's previous
  stage, whose last 5 steps together closed less than 1% of that gap, is
  stopped and flagged `abandoned` in the stored profile. Its
  log-likelihood is a lower bound. `Inf` never abandons.

- c_profile_window:

  The bootstrap window of `c_boot_search = "window"`: the number of
  candidates either side of the full-sample \\C\_{EV}\\ (default 3). It
  counts candidate *positions*, so its span in counts depends on how
  densely the observed values lie near \\C\_{EV}\\. Each replicate's
  window is stored as `$c_window` on the replicate.

- c_boot_search:

  How a bootstrap replicate searches for \\C\_{EV}\\ under
  `c_search = "profile"`. `"ascent"` (the default since round 13f) runs
  the coordinate ascent in each replicate, warm-started at the
  full-sample estimates, so at the full-sample profile maximum of
  \\C\_{EV}\\, and searching the whole full-sample `c.lim`. `"window"`
  instead profiles the candidates in a window around the full-sample
  \\C\_{EV}\\ (see `c_profile_window`), each fit warm-started from the
  full-sample estimates, and keeps the replicate's final fit inside that
  window. In round 13e's comparison on `hks` (300 replicates) the window
  barely changed the bootstrap interval widths but took 20 to 50
  minutes, against 2.6 minutes for the ascent, whose \\C\_{EV}\\ spread
  (147 to 209) was as wide as a window of 5 candidates or wider. Under
  `c_search = "ascent"` every replicate uses the ascent and this
  argument is unused.

- c_profile_parallel_min:

  Under `c_search = "profile"`, the full-sample search runs
  sequentially, whatever the future plan, when its warm-start ascent fit
  was quick (round 13g): its fits are then too cheap for parallel
  workers to pay off (on a 100-row data set, 10 workers were slower than
  one). `"auto"` (the default since round 13h) calls the ascent quick
  when it took less than 15 times the plan's overhead per future,
  measured once per session and plan (in 50-100 ms on a multisession
  plan), so the choice does not depend on how fast the machine is. A
  number is a fixed threshold in seconds (0.05 was the default in round
  13g); `0` always uses the plan and `Inf` never does. A plan with one
  worker always runs the search sequentially. The fits use no random
  numbers, so the result is the same either way.

- convergence:

  The stopping rule of the EM at a fixed \\C\_{EV}\\ (round 13j).
  `"param_abs"` (the default) stops when the largest absolute parameter
  change of an EM step is at most `max.diff.par`. `"loglik_rel"` also
  requires the relative change of the log-likelihood, \\\|\Delta\ell\| /
  (\|\ell\| + 1)\\, to be below `loglik_rel_tol`. It is stricter: in
  round 13j's simulation it recovered over 99% of the bootstrap spread
  of fully converged replicates at every sample size, against 96-99% for
  the default, at 1.35-1.45 times the default's bootstrap time. The rule
  applies to every EM run: the full-sample fit, the \\C\_{EV}\\ search
  and bootstrap replicates.

- loglik_rel_tol:

  The tolerance on the relative log-likelihood change of
  `convergence = "loglik_rel"`.

- scaled_every, scaled_tol:

  A fallback for slow fits (round 13j). An EM run at a fixed \\C\_{EV}\\
  that has not met `convergence` after a multiple of `scaled_every`
  steps also stops when no parameter changed in the last step by more
  than `scaled_tol` times its standard error, computed from a numerical
  Hessian of the log-likelihood there. On a nearly flat ridge, where a
  coefficient is barely identified (`hks` with eight covariates), the
  absolute rule otherwise runs for hundreds of steps while the
  log-likelihood gains a few hundredths, and bootstrap replicates reach
  `max.no.em.steps` and are dropped as degenerate (5 of 6 on that
  model). Such a stop counts as converged. `scaled_every = 0` turns the
  fallback off; with `max.diff.par = 0.01` that is the rule before round
  13j.

- kappa_floor:

  For `evinf_family(ev = "gpd")` fits (round 14): the smallest scale the
  extreme-value state may take, as a share of \\C\_{EV}\\: every
  exceedance's \\\kappa_i \ge\\ `kappa_floor` \\\times C\_{EV}\\, where
  the exceedances are the observations with \\y_i \ge C\_{EV}\\ (in a
  bootstrap replicate, the resample's, counted with their multiplicity),
  the only ones with extreme-value-state likelihood. A number in \\(0,
  1\]\\, default 0.1. As \\\kappa \to 0\\ the generalized Pareto puts
  all its mass at \\C\_{EV}\\, so on data with a spike (heaping) at one
  value the likelihood can be raised without bound by letting \\\kappa\\
  collapse there; the floor rules that out. At \\C\_{EV} = 50\\ and
  \\\alpha = 1\\ it caps the EV state's mass at \\C\_{EV}\\ at about
  0.17. The M-step never steps below it, and a fit that ends within 1%
  of it records `$kappa_at_floor = TRUE`. Observations below \\C\_{EV}\\
  are not bounded: their \\\kappa_i\\ never enters the likelihood, and
  bounding it would let the covariate values of rows the extreme-value
  state does not see truncate the scale coefficients (round 15b; until
  then every row was bounded).
  [`predict()`](https://rdrr.io/r/stats/predict.html) does not clamp
  them, and [`check_evinf()`](check_evinf.md) counts those outside the
  bounds. Ignored for `ev = "pareto"`.

- kappa_ceiling:

  For `evinf_family(ev = "gpd")` fits (round 15): the largest scale the
  extreme-value state may take, as a multiple of \\C\_{EV}\\: every
  exceedance's \\\kappa_i \le\\ `kappa_ceiling` \\\times C\_{EV}\\. A
  number in \\(1, \infty\]\\, default 1000; `Inf` disables it. As
  \\\kappa \to \infty\\ with \\\alpha / \kappa\\ held fixed, the
  generalized Pareto tends to a geometric (exponential) tail, which the
  \\(\alpha, \kappa)\\ parametrisation reaches only as a limit. On a
  light tail, or with few exceedances, the likelihood keeps rising
  toward that limit, and without a ceiling the fit drifts there (both
  coefficients growing without bound) until `max.no.em.steps`. The
  ceiling stops it near the limit instead. Like the floor it binds on
  the exceedances only, and the M-step never steps above it. A fit that
  ends within 1% of it records `$kappa_at_ceiling = TRUE`; such a fit,
  or bootstrap replicate, is converged and usable, not degenerate: its
  EV tail is close to geometric. (A reparametrisation in \\(\alpha /
  \kappa, 1 / \alpha)\\, which contains the limit, is deferred.) Ignored
  for `ev = "pareto"`.

## Value

A list of class `"evinf_control"`.

## Details

When `c.lim = NULL`, [`evzinb()`](evzinb.md) / [`evinb()`](evinb.md)
choose a range from the data with
[`evinf_c_lim_default()`](evinf_c_lim_default.md): from the median of
the positive response values up to the largest observed value below the
10th-largest observation. The chosen range is printed with a message and
stored in `object$control$c.lim`. Before round 13e the range started at
the 90th (or 75th) percentile; see
[`evinf_c_lim_legacy()`](evinf_c_lim_default.md) for that rule and for
how to reproduce earlier fits.

## Examples

``` r
evinf_control(max.no.em.steps = 300, c.lim = c(20, 500))
#> <evinf_control>
#>   max.diff.par             0.001
#>   convergence              param_abs
#>   max.no.em.steps          300
#>   max.no.em.steps.warmup   5
#>   c.lim                    20, 500
#>   prune.c.range            FALSE
#>   pdf.pl.type              exact
#>   init.Alpha.NB            0.01
#>   init.C                   NULL (data-driven)
#>   c_search                 profile
```
