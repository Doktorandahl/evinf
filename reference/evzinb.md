# Running an extreme value and zero inflated negative binomial model with bootstrapping

Running an extreme value and zero inflated negative binomial model with
bootstrapping

## Usage

``` r
evzinb(
  formula_nb,
  formula_zi = NULL,
  formula_evi = NULL,
  formula_pareto = NULL,
  data,
  bootstrap = TRUE,
  n_bootstraps = 100,
  multicore = NULL,
  ncores = NULL,
  block = NULL,
  weights = NULL,
  time = NULL,
  bootstrap_scheme = NULL,
  block_length = NULL,
  family = evinf_family(),
  formula_scale = NULL,
  boot_seed = NULL,
  start_seed = NULL,
  control = evinf_control(),
  max.diff.par,
  max.no.em.steps,
  max.no.em.steps.warmup,
  c.lim,
  prune.c.range,
  max.upd.par.zc.multinomial,
  max.upd.par.pl.multinomial,
  max.upd.par.nb,
  max.upd.par.pl,
  no.m.bfgs.steps.multinomial,
  no.m.bfgs.steps.nb,
  no.m.bfgs.steps.pl,
  pdf.pl.type,
  eta.int,
  init.Beta.multinom.ZC,
  init.Beta.multinom.PL,
  init.Beta.NB,
  init.Beta.PL,
  init.Alpha.NB,
  init.C,
  verbose = FALSE
)
```

## Arguments

- formula_nb:

  Formula for the negative binomial (count) component of the model. May
  include an [`offset()`](https://rdrr.io/r/stats/offset.html) term
  (\\\mu\_{NB} = \exp(x'\beta + offset)\\).

- formula_zi:

  Formula for the zero-inflation component of the model. If NULL taken
  as the same formula as nb, with any
  [`offset()`](https://rdrr.io/r/stats/offset.html) term stripped (an
  offset applies only where it is written explicitly, never by
  inheritance). May include its own
  [`offset()`](https://rdrr.io/r/stats/offset.html) term: since the
  zero-inflation logit is the log-odds of the zero state *against* the
  count state, an offset there shifts that log-odds, e.g.
  `offset(log(exposure))` makes a larger exposure relatively less likely
  to land in the structural-zero state.

- formula_evi:

  Formula for the extreme-value inflation component of the model. If
  NULL taken as the same formula as nb, offset stripped as above. May
  include its own [`offset()`](https://rdrr.io/r/stats/offset.html) term
  (e.g. `offset(log(population))` for a probability of an extreme event
  that scales with exposure), read the same way: it shifts the EVI
  log-odds against the count state.

- formula_pareto:

  Formula for the pareto (extreme value) component of the model. If NULL
  taken as the same formula as nb, offset stripped as above.
  [`offset()`](https://rdrr.io/r/stats/offset.html) is **not** supported
  here (errors if present): an offset on a shape parameter has no clear
  reading.

- data:

  data to run the model on

- bootstrap:

  Should bootstrapping be performed. Needed to obtain standard errors
  and p-values

- n_bootstraps:

  Number of bootstraps to run. For use of bootstrapped p-values, at
  least 1,000 bootstraps are recommended. For approximate p-values, a
  lower number can be sufficient. A high share of degenerate replicates
  (see [`failed_bootstraps()`](failed_bootstraps.md) and
  [`check_evinf()`](check_evinf.md)) signals a thin tail sample: few
  observations at or above \\C\_{EV}\\ in many resamples, too few to pin
  down the Pareto shape (consider a simpler `formula_pareto`).

- multicore:

  Bootstrap parallelisation shortcut. The default (`NULL`) respects
  whatever `future` plan is currently set (see the **Parallel
  processing** section). `TRUE` sets a temporary
  [`multisession`](https://future.futureverse.org/reference/multisession.html)
  plan for the duration of the call; `FALSE` forces sequential
  execution. The previous plan is always restored on exit.

- ncores:

  Number of workers when `multicore = TRUE`. Default (`NULL`) is one
  less than the number of available cores. Ignored when `multicore` is
  `NULL` or `FALSE`.

- block:

  Optional case-identifier column for block bootstrapping, given either
  as a bare column name (`block = id`) or a string (`block = "id"`).
  Note that the bundled [`hks`](hks.md) data contain no conflict
  identifier, so the conflict-level cluster bootstrap in Randahl and
  Vegelius (2024) cannot be reproduced from them directly (see
  [`?hks`](hks.md)).

- weights:

  Optional observation weights (round9 D.2), given as a bare column name
  (`weights = wt`), a string naming a column (`weights = "wt"`), or a
  numeric vector. Must be positive and finite; need not be integers
  (analytic weights are allowed, not just frequency counts).
  **Frequency-weight semantics**: every observation's contribution to
  the log-likelihood and to the EM/M-step accumulations is multiplied by
  its weight, and [`nobs()`](https://rdrr.io/r/stats/nobs.html) – and
  therefore `AIC`, `BIC` and the approximate t-based p-values – use
  `sum(weights)`, not the row count (see `sum_weights` in
  [`glance.evzinb`](glance.evzinb.md)). This interpretation of AIC/BIC
  assumes the weights really are frequency weights (repeat-count
  equivalents); for analytic weights the information-criterion values
  are still computed this way but their usual interpretation is weaker.
  **`weights` does not give design-based standard errors for survey
  data** – a sampling weight changes the point estimate, not the
  variance under the sampling design; for that, resample primary
  sampling units with `block =` instead. The bootstrap resamples rows
  exactly as without weights and carries each drawn row's weight along
  (the resampling probabilities themselves are not reweighted).

- time:

  Optional time index for panel/time-series bootstrap resampling (round9
  F), given as a bare column name (`time = t`) or a string
  (`time = "t"`); required for
  `bootstrap_scheme %in% c("moving_block", "stationary")`. Must be
  strictly increasing within every `block` unit's rows as they already
  appear in the data – this is never sorted for you; sort `data` by
  `(block, time)` first if it isn't already.

- bootstrap_scheme:

  One of `"iid"` (plain row resampling, the default when `block` is not
  given), `"cluster"` (resample whole `block` units, the default when
  `block` is given – what `block =` has always done), `"moving_block"`
  or `"stationary"` (block-resample each unit's own time series; see
  Kunsch 1989 / Politis and Romano 1994). The two block schemes need
  `time`; `block` is optional for them (the whole data is treated as one
  unit when omitted). With overlapping blocks the out-of-bag set is
  smaller and more temporally correlated than under iid resampling, so
  out-of-bag error ([`oob_evaluation`](oob_evaluation.md)) is optimistic
  relative to genuine forecasting performance; each bootstrap
  replicate's realised out-of-bag fraction is stored as `$oob_fraction`
  next to `$boot_id`.

- block_length:

  Block length for
  `bootstrap_scheme %in% c("moving_block", "stationary")`; `NULL` (the
  default) uses `ceiling(T^(1/3))` for each unit's own length \\T\\ (a
  message names the value(s) used, once, at the original fit – not on
  every bootstrap replicate).

- family:

  An [`evinf_family()`](evinf_family.md) object, or a string as
  shorthand for its `count` argument (round9 E.0/E.1/E.2), e.g.
  `family = "poisson"`. The default reproduces today's
  negative-binomial, mixture-zero model exactly. `count = "poisson"`
  drops `Alpha.NB` entirely (not merely fixes it): it is absent from
  `par.all`, [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html), and shown
  as absent (not `NA`) in
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html).
  `zero = "hurdle"` makes the zero state own every zero (rather than
  competing with the count state for them) and zero-truncates the count
  state; verified to match
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html)'s
  coefficients and log-likelihood to numerical precision when the
  extreme-value state is unreachable.

- formula_scale:

  Formula for the scale of the extreme-value state when
  `family = evinf_family(ev = "gpd")` (evinf 1.1.0, experimental; see
  [`evinf_family`](evinf_family.md)). It follows `family` in the
  argument list, after the arguments evinf 0.8.10 had, so give it by
  name: \\\kappa_i = C\_{EV} \exp(z_i'\delta)\\, so that \\\delta = 0\\
  is the Pareto model. `NULL` (the default) means `~ 1`, an
  intercept-only scale. Unlike the other components it does **not**
  default to `formula_nb`: the scale and the Pareto shape
  (`formula_pareto`) both describe the tail, and the same covariate set
  on both is only weakly identified. May include an
  [`offset()`](https://rdrr.io/r/stats/offset.html) term (e.g.
  `offset(log(population))` for exceedances whose size scales with
  exposure). Supplying it with `ev = "pareto"` is an error.

- boot_seed:

  Optional bootstrap seed for reproducibility. When supplied it is used
  as-is; when `NULL` a seed is drawn and recorded, so
  `object$boot_seeds` is always populated for a bootstrapped model (see
  [`add_bootstraps`](add_bootstraps.md)).

- start_seed:

  Optional seed for the perturbed starts when `control$n_starts > 1`
  (round10 G.1); recorded as `object$start_seed` (`NULL` for the default
  `n_starts = 1`, same as `boot_seed` for an unbootstrapped fit). Unused
  otherwise.

- control:

  An [`evinf_control()`](evinf_control.md) object holding the EM tuning
  settings (tolerances, candidate range for \\C\_{EV}\\, BFGS steps,
  starting values, ...).

- max.diff.par, max.no.em.steps, max.no.em.steps.warmup, c.lim,
  prune.c.range, max.upd.par.zc.multinomial, max.upd.par.pl.multinomial,
  max.upd.par.nb, max.upd.par.pl, no.m.bfgs.steps.multinomial,
  no.m.bfgs.steps.nb, no.m.bfgs.steps.pl, pdf.pl.type, eta.int,
  init.Beta.multinom.ZC, init.Beta.multinom.PL, init.Beta.NB,
  init.Beta.PL, init.Alpha.NB, init.C:

  **Deprecated.** These EM tuning arguments still work but should be
  passed through `control = evinf_control(...)`; supplying one directly
  overrides the corresponding `control` element and emits a warning. See
  [`evinf_control`](evinf_control.md) for their meaning. Will be removed
  in a future release.

- verbose:

  Logical: should progress of the full run of the model be tracked?

## Value

An object of class 'evzinb'

## Parallel processing

Bootstrap fits (and the per-bootstrap work in
[`add_bootstraps`](add_bootstraps.md), [`lr_test`](lr_test.md),
[`compare_models`](compare_models.md),
[`predict.evzinb`](predict.evzinb.md) and
[`marginal_effects`](marginal_effects.md)) are dispatched with furrr on
top of a future plan. Set the plan once for your session and leave
`multicore` at its default:


    future::plan(future::multisession, workers = 8)
    progressr::handlers(global = TRUE)   # opt in to progress bars
    model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 1000)

Any `future` backend works (`multisession`, `cluster`, `callr`, a HPC
batchtools plan, ...). As a convenience `multicore = TRUE` sets a
temporary `multisession` plan for the single call and restores the
previous plan on exit. Large models may need
`options(future.globals.maxSize = <bytes>)` to raise the default limit
on the data shipped to each worker.

A fitted model keeps its formulas, and each formula keeps the
environment it was written in, as with
[`lm()`](https://rdrr.io/r/stats/lm.html). Fitted inside a function,
that environment is the function's frame, so every large object the
frame holds (a big data set, an earlier fit) travels with the model to
every parallel worker, and into
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html). Fit at top level, or
keep large objects out of the fitting function's frame.

## Reproducibility

The bootstrap **resample indices** (`object$bootstraps[[i]]$boot_id`)
are fully determined by `boot_seed` and are independent of the future
backend, the number of workers, and chunking — a fixed seed always draws
the same resamples.

The **fitted coefficients** are reproducible only to within
floating-point noise. BLAS operations are not bit-reproducible across
processes, so a sequential run and a `multisession` run of the same seed
can differ in the last few digits; and because the EM log-likelihood can
have close local optima, an occasional replicate converges to a
different one under a different backend. For replication material,
record the `future` plan and
[`utils::sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html)
alongside `boot_seed`, and produce the canonical set of estimates under
a single fixed plan.

## Examples

``` r
# \donttest{
data(sim_evzinb)
# sim_evzinb was drawn with the exposure as an offset in the count state
# (see ?sim_evzinb); this is the model it was drawn from.
model <- evzinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
                data = sim_evzinb, n_bootstraps = 5, boot_seed = 1)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(model)
#>  count_(Intercept)           count_x1           count_x2           count_x3 
#>          1.0151695          0.5052657         -0.3361708          0.1772484 
#>   zero_(Intercept)            zero_x1            zero_x2            zero_x3 
#>         -1.1964741          0.1059923          0.5516819         -0.1726013 
#>    evi_(Intercept)             evi_x1             evi_x2             evi_x3 
#>         -3.1376489          0.7332467          0.2953825          0.5075529 
#> pareto_(Intercept)          pareto_x1          pareto_x2          pareto_x3 
#>          0.9898240         -0.2481086          0.4033707         -0.2297661 
#>           alpha_nb               c_ev 
#>          0.5714911         50.0000000 
# }

# Peacekeeping and one-sided violence, with an in-formula log1p() transform
# for the Pareto (extreme-value) component (see `?hks`).
# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") over the default range
# takes about 30 s on hks without a parallel plan, so this example
# searches a narrow range around the profile maximum (C_EV = 195) with the
# cheaper ascent, at the tolerance before round 13j (max.diff.par = 0.01;
# the default is 1e-3). Set future::plan(future::multisession) and drop
# `control` for the default search.
hks_mod <- evzinb(
  osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp,
  formula_pareto = ~ log1p(troopLag),
  data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
  control = evinf_control(c_search = "ascent", c.lim = c(180, 215),
                          max.diff.par = 0.01)
)
summary(hks_mod)
#> EVZINB model summary
#> ====================
#> 
#> Count component (negative binomial)
#>                       Estimate Std. Error approx t Pr(boot)
#> (Intercept)           3.095120   2.115510    1.463     <0.5
#> troopLag             -0.138648   0.010922  -12.694     <0.5
#> policeLag            -2.859528   0.379249   -7.540     <0.5
#> militaryobserversLag  5.772610   0.300271   19.225     <0.5
#> epduration           -0.002302   0.001383   -1.665     <0.5
#> lntpop               -0.152777   0.193462   -0.790        1
#> brv_AllLag_log        0.014579   0.028772    0.507     <0.5
#> osvAllLagDum          0.461723   0.197230    2.341     <0.5
#> incomp                0.854475   0.087328    9.785     <0.5
#> 
#> Zero-inflation component
#>                        Estimate Std. Error approx t Pr(boot)
#> (Intercept)           9.209e+00  1.410e+00    6.532     <0.5
#> troopLag              1.692e-01  4.281e-02    3.951     <0.5
#> policeLag            -1.004e-01  1.546e+00   -0.065        1
#> militaryobserversLag -3.896e+00  7.916e-01   -4.922     <0.5
#> epduration           -5.760e-03  4.059e-05 -141.918     <0.5
#> lntpop               -5.203e-01  9.131e-02   -5.698     <0.5
#> brv_AllLag_log       -3.721e-01  9.147e-04 -406.781     <0.5
#> osvAllLagDum         -3.220e+00  1.855e-01  -17.362     <0.5
#> incomp               -9.173e-01  3.318e-01   -2.764     <0.5
#> 
#> Extreme-value inflation component
#>                        Estimate Std. Error approx t Pr(boot)
#> (Intercept)          -21.975425   1.221696  -17.988     <0.5
#> troopLag               0.186052   0.069857    2.663     <0.5
#> policeLag             -4.152851   1.553523   -2.673     <0.5
#> militaryobserversLag  -6.159662   1.297048   -4.749     <0.5
#> epduration            -0.005912   0.001831   -3.229     <0.5
#> lntpop                 1.298459   0.004888  265.668     <0.5
#> brv_AllLag_log         0.060695   0.050295    1.207     <0.5
#> osvAllLagDum          -0.117550   0.317112   -0.371     <0.5
#> incomp                 3.660788   0.322672   11.345     <0.5
#> 
#> Pareto (extreme value) component
#>                 Estimate Std. Error approx t Pr(boot)
#> (Intercept)      0.01673    0.12315    0.136        1
#> log1p(troopLag) -0.94803    0.08880  -10.676     <0.5
#> 
#> ----------------------------------------
#> alpha_NB: 2.538   C_EV: 195
#> Observations at or above C_EV: 103
#> Mean state proportions:  zero = 0.715   count = 0.267   evi = 0.018
#> Observations: 3746   Parameters: 31   df: 3715
#> logLik: -5575   AIC: 11210   BIC: 11400   Converged: TRUE
#> Bootstraps: failed = 0, degenerate = 0
glance(hks_mod)
#> # A tibble: 1 × 25
#>    nobs sum_weights  npar family  alpha parameter    aic    bic logLik converged
#>   <int>       <dbl> <int> <chr>   <dbl>     <dbl>  <dbl>  <dbl>  <dbl> <lgl>    
#> 1  3746        3746    31 nbinom…  2.54       195 11212. 11405. -5575. TRUE     
#> # ℹ 15 more variables: c_converged <lgl>, n_above_c <int>, n_em_steps <int>,
#> #   min_alpha_pl <dbl>, n_bootstraps <int>, n_failed_bootstraps <int>,
#> #   n_degenerate_bootstraps <int>, n_c_on_boundary <int>,
#> #   oob_fraction_mean <dbl>, oob_fraction_min <dbl>, oob_fraction_max <dbl>,
#> #   n_starts <int>, n_starts_at_best <int>, median_boot_em_steps <dbl>,
#> #   n_boot_c_capped <int>
predict(hks_mod, type = "harmonic")
#>    [1] 1.370663e+02 1.787485e+02 1.962745e+02 1.670590e+02 1.887975e+02
#>    [6] 3.536925e+01 3.534663e+01 3.532392e+01 3.530111e+01 3.527821e+01
#>   [11] 3.525522e+01 3.690513e+01 3.688005e+01 3.685487e+01 3.682958e+01
#>   [16] 3.680420e+01 3.677872e+01 3.675313e+01 3.672744e+01 3.670164e+01
#>   [21] 3.667574e+01 3.664974e+01 3.662364e+01 3.480870e+01 3.478452e+01
#>   [26] 3.476025e+01 3.473587e+01 3.471140e+01 3.468683e+01 3.466216e+01
#>   [31] 3.463739e+01 3.461253e+01 1.243859e+02 3.456249e+01 3.453732e+01
#>   [36] 1.329622e+01 2.355085e+01 2.462191e+01 1.325060e+01 2.424427e+01
#>   [41] 1.073361e+00 1.075211e+00 1.077066e+00 1.078925e+00 1.080788e+00
#>   [46] 1.082655e+00 1.114913e+00 1.116790e+00 1.118671e+00 1.120556e+00
#>   [51] 1.122446e+00 1.124339e+00 1.126236e+00 1.128137e+00 1.130042e+00
#>   [56] 1.131952e+00 1.133865e+00 1.135782e+00 1.104739e+00 1.106663e+00
#>   [61] 1.108591e+00 1.110523e+00 1.112458e+00 1.114398e+00 1.116342e+00
#>   [66] 1.118290e+00 1.120242e+00 1.277568e+01 1.124158e+00 1.126122e+00
#>   [71] 1.240263e+02 1.236663e+02 1.233065e+02 1.229470e+02 1.225878e+02
#>   [76] 1.222288e+02 1.218701e+02 1.215118e+02 1.211537e+02 1.207959e+02
#>   [81] 1.204384e+02 1.703146e+02 1.796132e+02 1.739059e+02 1.587346e+02
#>   [86] 1.487438e+02 1.590931e+02 1.203234e+02 1.199620e+02 1.196009e+02
#>   [91] 3.005667e+01 1.188797e+02 3.002003e+01 1.202367e+02 1.198716e+02
#>   [96] 1.195069e+02 1.191426e+02 1.187787e+02 1.184151e+02 1.180520e+02
#>  [101] 1.176892e+02 1.605831e+02 1.548626e+02 1.166035e+02 1.628649e+02
#>  [106] 1.562184e+02 1.538835e+02 1.173178e+02 1.596375e+02 1.438617e+02
#>  [111] 1.364211e+02 1.380010e+02 1.485766e+02 1.510408e+02 1.257740e+02
#>  [116] 1.260511e+02 1.275381e+02 1.355503e+02 1.158576e+02 1.287856e+02
#>  [121] 1.239486e+02 6.834507e+01 1.335436e+02 1.524662e+02 1.562399e+02
#>  [126] 1.714225e+02 1.432475e+02 1.472316e+02 6.418909e+01 1.383026e+02
#>  [131] 1.207576e+02 4.699156e+01 1.488882e+02 5.192513e+01 2.049117e+02
#>  [136] 2.119693e+02 2.324758e+02 7.892281e+01 7.897554e+01 1.009902e+02
#>  [141] 2.829998e+02 2.765085e+02 2.615435e+02 2.568380e+02 2.637653e+02
#>  [146] 2.622383e+02 2.642727e+02 2.390181e+02 7.374327e+01 2.301677e+02
#>  [151] 2.305309e+02 2.093221e+02 2.131491e+02 2.601283e+02 2.642587e+02
#>  [156] 2.504694e+02 2.953951e+02 3.066233e+02 3.195065e+02 2.658601e+02
#>  [161] 2.700141e+02 2.336469e+02 6.718438e+01 1.939819e+02 6.082169e+01
#>  [166] 1.767862e+01 1.402028e+01 1.449446e+01 1.695702e+01 1.654121e+01
#>  [171] 1.328699e+01 1.358798e+01 1.371560e+01 1.442079e+01 1.514183e+01
#>  [176] 1.814474e+01 1.710561e+01 1.354229e+01 1.476605e+01 1.541918e+01
#>  [181] 1.575894e+01 1.545090e+01 1.543010e+01 1.702576e+01 2.440895e+01
#>  [186] 2.168519e+01 2.345607e+01 2.069148e+01 2.393969e+00 2.399153e+00
#>  [191] 2.404351e+00 2.409562e+00 2.414787e+00 2.420025e+00 2.425277e+00
#>  [196] 2.430541e+00 2.435820e+00 2.441111e+00 1.059575e+01 2.504108e+00
#>  [201] 2.509466e+00 2.514839e+00 2.520224e+00 1.070411e+01 2.531036e+00
#>  [206] 2.536462e+00 2.541901e+00 2.547354e+00 2.552820e+00 2.558299e+00
#>  [211] 2.563792e+00 2.563885e+00 2.569403e+00 2.574933e+00 2.580477e+00
#>  [216] 2.586035e+00 2.591606e+00 2.597190e+00 2.602788e+00 2.608400e+00
#>  [221] 2.614024e+00 2.619662e+00 2.625314e+00 2.664995e+00 2.670689e+00
#>  [226] 2.676396e+00 2.682117e+00 2.687851e+00 2.693599e+00 2.699360e+00
#>  [231] 2.705134e+00 2.710921e+00 6.600985e+00 2.722536e+00 7.440090e+00
#>  [236] 2.768878e+00 3.580223e+00 5.308751e+00 4.775540e+01 4.070427e+01
#>  [241] 7.738303e+00 4.188628e+01 4.279120e+01 3.521310e+01 4.042288e+01
#>  [246] 4.805320e+01 4.596994e+01 4.904295e+01 3.518999e+01 4.975279e+01
#>  [251] 4.783681e+01 4.534272e+01 4.851848e+01 4.890176e+01 4.986541e+01
#>  [256] 3.495001e+01 4.991104e+01 4.699332e+01 4.838045e+00 4.477038e+01
#>  [261] 4.594159e+01 2.995523e+00 4.957061e+01 4.978666e+01 5.134840e+01
#>  [266] 4.454035e+01 3.468025e+01 4.759833e+01 4.896556e+01 4.546135e+01
#>  [271] 5.102003e+01 4.497496e+01 5.197902e+01 4.032728e+01 5.940355e+00
#>  [276] 4.933551e+01 8.038631e+00 1.244155e+01 4.608243e+01 4.607264e+01
#>  [281] 1.189835e+01 3.437855e+01 4.048063e+01 4.489383e+01 3.436467e+01
#>  [286] 3.272653e+00 7.230151e+00 7.464137e+00 4.073268e+01 3.414967e+01
#>  [291] 4.241812e+01 4.613339e+01 4.782344e+01 4.472061e+01 4.626667e+01
#>  [296] 1.063342e+01 4.723944e+01 4.614362e+01 4.482138e+01 4.891471e+01
#>  [301] 4.570124e+01 4.514617e+01 4.540608e+01 4.639731e+01 4.748482e+01
#>  [306] 4.305860e+01 1.272205e+01 4.517524e+01 1.330485e+01 1.219000e+01
#>  [311] 1.300971e+01 1.341119e+01 4.434955e+01 4.217798e+01 4.454894e+01
#>  [316] 4.419543e+01 4.408649e+01 4.373573e+01 4.502446e+01 4.375625e+01
#>  [321] 4.209406e+01 4.353955e+01 4.232724e+01 1.428385e+01 4.177588e+01
#>  [326] 1.067040e+01 4.527639e+01 4.360503e+01 4.086116e+01 4.031676e+01
#>  [331] 1.336681e+01 4.087613e+01 4.199475e+01 4.107349e+01 4.353536e+01
#>  [336] 4.168424e+01 3.245337e+01 4.115289e+01 4.100010e+01 9.177733e+00
#>  [341] 3.868708e+01 3.876789e+01 4.104762e+01 4.112287e+01 4.148923e+01
#>  [346] 3.880347e+01 1.098669e+01 1.373250e+01 3.934785e+01 4.439044e+00
#>  [351] 8.508423e+00 5.898656e+01 2.170167e+01 1.161144e+01 1.291259e+01
#>  [356] 8.644507e+00 1.287602e+01 4.777606e+00 3.885593e+01 1.050405e+01
#>  [361] 4.804693e+01 4.516585e+01 4.407469e+01 1.183524e+01 4.126502e+01
#>  [366] 4.781576e+01 4.861364e+01 4.798160e+01 1.636446e+01 1.323644e+01
#>  [371] 1.054776e+01 1.114196e+01 1.309288e+01 6.725864e+00 1.438741e+01
#>  [376] 6.708603e+00 5.293019e+00 5.115360e+00 5.390039e+00 4.384813e+00
#>  [381] 4.246187e+00 4.253150e+00 4.341048e+00 4.375784e+00 4.383003e+00
#>  [386] 4.390223e+00 4.397444e+00 4.447597e+00 4.454929e+00 4.519991e+00
#>  [391] 4.527453e+00 2.456448e+00 2.461665e+00 2.466895e+00 2.472138e+00
#>  [396] 2.477395e+00 2.482665e+00 2.487949e+00 2.493246e+00 2.498556e+00
#>  [401] 4.547159e+01 2.509217e+00 2.559770e+00 6.185389e+01 3.635581e+01
#>  [406] 2.575965e+00 2.581390e+00 2.586829e+00 8.903776e+00 6.753551e+00
#>  [411] 5.137463e+01 2.608718e+00 2.614223e+00 2.619742e+00 2.669412e+00
#>  [416] 3.630555e+01 2.680555e+00 3.625060e+01 3.622283e+01 3.489196e+00
#>  [421] 2.703000e+00 2.708645e+00 2.714303e+00 2.719974e+00 2.725659e+00
#>  [426] 2.731357e+00 2.774836e+00 6.781132e+00 2.786328e+00 2.792093e+00
#>  [431] 2.797872e+00 2.803664e+00 2.809469e+00 2.815288e+00 3.949264e+01
#>  [436] 2.826964e+00 2.832822e+00 2.838693e+00 2.884350e+00 2.890261e+00
#>  [441] 2.896185e+00 2.902123e+00 3.582989e+01 3.579546e+01 2.920012e+00
#>  [446] 2.926001e+00 3.569119e+01 3.565610e+01 2.944046e+00 2.950087e+00
#>  [451] 3.015900e+00 3.021983e+00 3.028080e+00 3.034189e+00 3.040311e+00
#>  [456] 3.046446e+00 3.052593e+00 3.058753e+00 3.064926e+00 3.071111e+00
#>  [461] 3.077309e+00 3.083519e+00 3.152469e+00 3.158719e+00 3.164980e+00
#>  [466] 3.543880e+01 3.177540e+00 3.183839e+00 3.531533e+01 3.196472e+00
#>  [471] 3.202807e+00 3.209154e+00 4.845095e+01 3.221885e+00 4.026330e+01
#>  [476] 3.428373e+00 3.562169e+01 4.769267e+01 3.447693e+00 3.454156e+00
#>  [481] 3.460630e+00 3.467115e+00 3.473611e+00 3.480119e+00 3.486637e+00
#>  [486] 3.493167e+00 3.564763e+00 3.571315e+00 3.577877e+00 1.089946e+01
#>  [491] 3.591033e+00 3.597628e+00 3.604232e+00 3.610847e+00 3.617472e+00
#>  [496] 3.624108e+00 3.630754e+00 1.247094e+01 9.851808e+00 7.546413e+00
#>  [501] 8.108360e+00 3.731335e+00 6.502830e+00 3.744746e+00 3.751466e+00
#>  [506] 9.040106e+00 3.764933e+00 3.771681e+00 5.530921e+00 3.785205e+00
#>  [511] 1.196852e+01 4.035541e+00 4.042287e+00 1.001873e+01 4.055803e+00
#>  [516] 4.062573e+00 4.069351e+00 1.022387e+01 4.082929e+00 4.089729e+00
#>  [521] 4.096536e+00 4.103351e+00 4.365774e+00 4.372510e+00 4.379252e+00
#>  [526] 4.386000e+00 4.392754e+00 7.969101e+00 4.406277e+00 4.413048e+00
#>  [531] 4.419823e+00 4.426604e+00 2.249948e+01 4.440180e+00 4.568644e+00
#>  [536] 4.575383e+00 4.582127e+00 4.588874e+00 4.595625e+00 4.602381e+00
#>  [541] 4.609139e+00 4.615902e+00 4.622668e+00 4.629437e+00 4.636210e+00
#>  [546] 4.642985e+00 4.770791e+00 4.777498e+00 3.374238e+01 3.367663e+01
#>  [551] 3.361090e+01 3.354520e+01 3.347953e+01 4.817780e+00 4.824499e+00
#>  [556] 4.831220e+00 4.837942e+00 4.844665e+00 4.969321e+00 4.975959e+00
#>  [561] 4.982597e+00 4.989235e+00 4.995872e+00 5.002509e+00 5.009146e+00
#>  [566] 5.015782e+00 5.022417e+00 3.271112e+01 5.035685e+00 5.042317e+00
#>  [571] 3.271280e+01 5.167863e+00 3.257665e+01 4.255345e+01 4.234977e+01
#>  [576] 3.237290e+01 3.828898e+01 5.207007e+00 5.213521e+00 4.143352e+01
#>  [581] 4.030872e+01 3.818022e+01 4.095060e+01 8.799905e+00 1.439047e+01
#>  [586] 3.187485e+01 5.373494e+00 5.379864e+00 5.386228e+00 5.392587e+00
#>  [591] 5.483436e+00 5.489976e+00 5.496510e+00 1.298619e+01 2.986673e+00
#>  [596] 2.992064e+00 2.997468e+00 3.002886e+00 3.008316e+00 3.013759e+00
#>  [601] 3.019215e+00 3.024684e+00 7.701039e+00 5.876072e+00 3.041169e+00
#>  [606] 1.338630e+01 1.400107e+01 2.102118e+01 3.062987e+00 3.068559e+00
#>  [611] 3.074144e+00 3.079743e+00 3.085354e+00 3.090978e+00 3.096614e+00
#>  [616] 3.102264e+00 3.107927e+00 3.321738e+00 3.327449e+00 3.333173e+00
#>  [621] 3.338909e+00 3.344658e+00 3.350419e+00 3.356193e+00 3.361979e+00
#>  [626] 3.367777e+00 3.373588e+00 3.379411e+00 3.385247e+00 3.605461e+00
#>  [631] 3.611321e+00 3.617193e+00 3.623077e+00 3.628973e+00 3.634880e+00
#>  [636] 3.640800e+00 3.646730e+00 3.652673e+00 3.658627e+00 3.664593e+00
#>  [641] 3.670570e+00 2.549690e+01 1.288570e+01 5.981491e+01 1.288586e+01
#>  [646] 2.758891e+01 1.288596e+01 1.288599e+01 1.288601e+01 7.838306e+01
#>  [651] 7.816806e+01 7.795329e+01 1.342373e+01 1.108350e+02 7.900183e+01
#>  [656] 7.878132e+01 7.856107e+01 7.834107e+01 1.070191e+02 1.035743e+02
#>  [661] 1.341908e+01 1.341842e+01 7.724509e+01 1.341705e+01 7.846106e+01
#>  [666] 7.823663e+01 8.345667e+01 7.778866e+01 7.756513e+01 7.734190e+01
#>  [671] 7.711897e+01 7.689636e+01 3.686865e+01 1.395421e+01 1.395278e+01
#>  [676] 7.600902e+01 2.793586e+01 7.715924e+01 8.208780e+01 1.450412e+01
#>  [681] 7.647970e+01 1.449983e+01 1.449764e+01 7.580327e+01 1.449320e+01
#>  [686] 1.449094e+01 7.513001e+01 1.448634e+01 1.298889e+01 9.625902e+01
#>  [691] 7.011046e+01 6.990560e+01 6.970108e+01 1.298470e+01 6.929305e+01
#>  [696] 6.908953e+01 9.147635e+01 6.868353e+01 1.297998e+01 6.827890e+01
#>  [701] 3.051143e+01 7.576936e+01 9.388110e+01 6.848938e+01 8.633730e+01
#>  [706] 8.780845e+01 6.787601e+01 2.413187e+01 6.746895e+01 3.525754e+01
#>  [711] 8.253711e+01 8.057288e+01 4.373474e+01 9.883095e+01 8.927757e+01
#>  [716] 9.861586e+01 1.984489e+01 7.032563e+01 1.982298e+01 4.699195e+01
#>  [721] 9.459523e+01 5.069621e+01 3.990262e+01 2.755926e+01 9.033053e+01
#>  [726] 9.705329e+01 5.089430e+01 1.394656e+01 8.576162e+01 9.128748e+01
#>  [731] 9.283946e+01 6.497087e+01 8.250932e+01 6.775494e+01 5.298240e+01
#>  [736] 5.351628e+01 4.863964e+01 8.893892e+01 8.187381e+01 5.395270e+01
#>  [741] 5.940615e+01 5.414110e+01 7.998081e+01 5.747805e+01 2.505459e+01
#>  [746] 2.035938e+01 6.232249e+01 1.425364e+01 3.557174e+01 6.259406e+01
#>  [751] 6.239313e+01 6.753075e+01 5.750979e+01 8.556153e+01 6.886507e+01
#>  [756] 5.893294e+01 1.459682e+01 5.587523e+01 2.068910e+01 6.195097e+01
#>  [761] 7.590867e+01 8.972751e+01 4.281822e+01 1.592169e+01 8.495654e+01
#>  [766] 8.839718e+01 6.350222e+01 7.838326e+01 7.987479e+01 5.691038e+01
#>  [771] 6.297076e+01 7.958891e+01 5.967207e+01 8.483273e+01 6.642010e+01
#>  [776] 8.337924e+01 6.110775e+01 6.090201e+01 5.667164e+01 1.633176e+01
#>  [781] 1.632269e+01 6.875282e+01 5.988150e+01 1.629518e+01 6.054234e+01
#>  [786] 7.508774e+01 1.681766e+01 5.992497e+01 8.072654e+01 5.951622e+01
#>  [791] 5.931269e+01 7.331913e+01 7.812772e+01 5.870551e+01 7.352580e+01
#>  [796] 7.153861e+01 8.464322e+01 8.489905e+01 8.330088e+01 8.082699e+01
#>  [801] 5.865776e+01 5.845405e+01 7.177237e+01 7.125314e+01 6.210649e+01
#>  [806] 6.896853e+01 6.349895e+01 7.139549e+01 6.329636e+01 5.782093e+01
#>  [811] 1.783271e+01 5.647491e+01 6.307358e+01 5.783073e+01 3.275708e+01
#>  [816] 6.022797e+01 6.295145e+01 7.705337e+01 5.853839e+01 7.220213e+01
#>  [821] 9.645510e+01 1.270621e+02 9.361082e+01 7.187386e+01 6.395013e+01
#>  [826] 5.500328e+01 5.687558e+01 6.278240e+01 5.957726e+01 6.627379e+01
#>  [831] 6.018958e+01 3.769275e+01 3.532408e+01 3.187320e+01 3.344137e+01
#>  [836] 3.535414e+01 4.028993e+01 3.716323e+01 3.241067e+01 3.771647e+01
#>  [841] 2.335348e+01 3.729971e+01 2.870639e+01 6.643093e+00 1.533540e+01
#>  [846] 5.921798e+01 9.407922e+01 5.895703e+01 8.925201e+01 3.709260e+01
#>  [851] 6.831215e+01 9.398868e+00 7.270186e+00 7.274329e+00 7.278476e+00
#>  [856] 7.602657e+00 3.114029e+01 7.610573e+00 7.614534e+00 7.618497e+00
#>  [861] 7.622461e+00 7.626427e+00 7.630395e+00 1.139432e+01 7.638334e+00
#>  [866] 7.642306e+00 7.646279e+00 7.994591e+00 7.998333e+00 8.002075e+00
#>  [871] 8.005817e+00 8.009558e+00 8.013300e+00 8.017040e+00 8.020781e+00
#>  [876] 8.024520e+00 8.028259e+00 8.031997e+00 8.035735e+00 8.385534e+00
#>  [881] 8.389011e+00 2.335980e+01 1.373802e+01 8.399427e+00 8.402893e+00
#>  [886] 8.406357e+00 3.531003e+01 1.080143e+01 8.416731e+00 8.420182e+00
#>  [891] 8.423631e+00 8.526308e+00 2.163297e+01 8.533025e+00 8.536378e+00
#>  [896] 7.696955e+01 6.902631e+01 8.546411e+00 6.365733e+01 3.701192e+01
#>  [901] 8.556403e+00 3.116899e+01 8.563040e+00 8.883850e+00 1.642769e+01
#>  [906] 7.760950e+01 7.251236e+01 3.395513e+01 3.656360e+01 7.063060e+01
#>  [911] 7.630922e+01 7.526009e+01 5.488404e+01 7.095155e+01 4.804574e+01
#>  [916] 3.397334e+01 7.642770e+01 6.078446e+01 6.300814e+01 7.749022e+01
#>  [921] 6.805063e+01 7.038732e+01 3.441197e+01 7.226564e+01 7.377302e+01
#>  [926] 7.338974e+01 6.394963e+01 7.086052e+01 6.576642e+01 6.802425e+01
#>  [931] 7.295911e+01 7.060427e+01 7.422595e+01 6.170340e+01 7.103880e+01
#>  [936] 6.549686e+01 6.983558e+01 2.876498e+01 6.716721e+01 6.883136e+01
#>  [941] 6.440411e+01 6.045718e+01 6.798814e+01 6.519368e+01 6.825971e+01
#>  [946] 9.695019e+00 5.185273e+01 2.503207e+01 6.167634e+01 5.141425e+01
#>  [951] 6.428577e+01 7.001611e+01 6.962611e+01 6.217077e+01 6.318158e+01
#>  [956] 6.430754e+01 6.538503e+01 6.529324e+01 5.960047e+01 5.851196e+01
#>  [961] 6.155069e+01 6.051006e+01 6.030537e+01 3.265214e+01 3.056742e+01
#>  [966] 1.818906e+01 6.489223e+01 5.960664e+01 6.263438e+01 2.730416e+01
#>  [971] 2.408389e+01 6.277338e+01 1.908259e+01 5.840728e+01 5.659905e+01
#>  [976] 1.132451e+01 1.132366e+01 6.231888e+01 6.695633e+01 1.132093e+01
#>  [981] 2.719583e+01 6.528028e+01 6.790427e+01 6.576465e+01 6.371074e+01
#>  [986] 6.307529e+01 6.611960e+01 6.276047e+01 6.351668e+01 6.054049e+01
#>  [991] 6.295765e+01 6.205614e+01 6.307847e+01 6.264165e+01 6.199820e+01
#>  [996] 6.196448e+01 6.046884e+01 6.223194e+01 6.010536e+01 2.724201e+01
#> [1001] 6.448677e+01 6.491828e+01 6.467670e+01 6.267663e+01 6.372049e+01
#> [1006] 6.357933e+01 6.308132e+01 6.223142e+01 3.697274e+01 6.193805e+01
#> [1011] 5.690905e+01 6.075208e+01 6.130905e+01 5.948605e+01 5.958488e+01
#> [1016] 6.056813e+01 5.894152e+01 5.892882e+01 5.704633e+01 5.938536e+01
#> [1021] 5.884012e+01 5.815948e+01 5.440358e+01 5.901204e+01 5.799662e+01
#> [1026] 5.530855e+01 5.640856e+01 5.601080e+01 3.069807e+01 5.628211e+01
#> [1031] 2.419686e+01 5.563671e+01 1.294819e+01 1.588992e+01 1.293623e+01
#> [1036] 1.341008e+01 1.340303e+01 1.339593e+01 5.706250e+01 5.456952e+01
#> [1041] 1.337436e+01 1.336708e+01 1.335974e+01 1.335236e+01 1.334494e+01
#> [1046] 1.629726e+01 1.332994e+01 3.910854e+00 1.738769e+00 5.476539e+00
#> [1051] 2.267724e+00 1.752709e+00 1.757382e+00 1.762067e+00 1.766766e+00
#> [1056] 1.771478e+00 1.776203e+00 1.780940e+00 1.834942e+00 1.839766e+00
#> [1061] 1.844603e+00 1.849453e+00 1.854317e+00 1.859194e+00 1.864084e+00
#> [1066] 1.868987e+00 1.873904e+00 1.878834e+00 1.883777e+00 1.888733e+00
#> [1071] 1.935977e+00 1.941009e+00 1.946054e+00 6.289340e+00 1.956185e+00
#> [1076] 1.961270e+00 1.966369e+00 1.971482e+00 1.976608e+00 1.981747e+00
#> [1081] 1.986900e+00 1.992067e+00 2.036817e+00 2.042054e+00 2.047304e+00
#> [1086] 2.052568e+00 2.057845e+00 2.063136e+00 2.068441e+00 2.073759e+00
#> [1091] 2.079091e+00 2.084437e+00 2.089796e+00 2.095169e+00 2.101167e+00
#> [1096] 2.106568e+00 2.111982e+00 2.117410e+00 2.122852e+00 2.128308e+00
#> [1101] 2.133777e+00 2.139260e+00 2.144756e+00 2.150266e+00 2.155790e+00
#> [1106] 2.161328e+00 1.944988e+00 3.792542e+00 1.954708e+00 1.959588e+00
#> [1111] 1.964481e+00 1.969387e+00 7.736551e+00 4.446592e+00 1.984187e+00
#> [1116] 1.989146e+00 1.994119e+00 2.050536e+00 2.055584e+00 2.060645e+00
#> [1121] 2.065720e+00 2.070808e+00 2.075910e+00 2.081025e+00 2.086153e+00
#> [1126] 2.091295e+00 2.096451e+00 2.101620e+00 2.106803e+00 2.162130e+00
#> [1131] 2.167384e+00 2.172651e+00 2.177931e+00 2.183225e+00 2.188533e+00
#> [1136] 2.193854e+00 2.199189e+00 2.204538e+00 2.209900e+00 2.215276e+00
#> [1141] 2.220665e+00 7.956101e+01 3.945810e+01 4.349204e+01 2.773531e+01
#> [1146] 1.403479e+01 1.143816e+02 2.605082e+01 2.420893e+01 5.423008e+01
#> [1151] 6.871711e+01 7.409512e+01 2.965301e+01 7.158683e+01 1.914653e+01
#> [1156] 6.715295e+01 7.033664e+01 9.764347e+00 1.314435e+01 6.561009e+00
#> [1161] 4.929421e+01 5.316791e+01 2.527676e+01 3.049618e+01 6.616866e+01
#> [1166] 2.270060e+01 1.108466e+01 2.623061e+01 5.893265e+01 9.098639e+00
#> [1171] 1.925276e+01 1.252748e+02 1.709746e+02 4.371455e+01 2.729354e+01
#> [1176] 2.098981e+01 2.057896e+01 1.611255e+01 1.523358e+01 6.708867e+00
#> [1181] 1.084945e+01 7.196852e+01 7.374063e+00 7.499949e+00 6.378625e+00
#> [1186] 6.175575e+00 6.080156e+00 6.249040e+00 1.007228e+01 5.965395e+00
#> [1191] 6.224149e+00 6.580314e+00 6.136462e+00 7.304155e+00 8.651992e+00
#> [1196] 6.875912e+00 9.490719e+00 7.998104e+00 6.915443e+00 6.800824e+00
#> [1201] 6.211673e+00 5.510335e+00 5.824367e+00 4.816133e+00 4.787301e+00
#> [1206] 3.924807e+00 3.031989e+00 4.520358e+00 6.451294e+00 2.790244e+00
#> [1211] 5.298146e+00 2.277281e+00 1.815996e+01 2.108589e+01 2.275178e+01
#> [1216] 2.267300e+01 2.463667e+01 3.221052e+01 3.987036e+01 1.866559e+01
#> [1221] 5.919136e+01 5.585585e+01 5.362770e+01 5.554125e+01 5.725819e+01
#> [1226] 4.979748e+01 4.626434e+01 2.292549e+01 1.651425e+01 4.325994e+01
#> [1231] 4.778512e+01 5.276799e+01 5.189098e+01 4.013899e+01 4.005161e+01
#> [1236] 4.794852e+01 4.885491e+01 5.067676e+01 4.836517e+01 3.973647e+01
#> [1241] 5.192521e+01 3.956766e+01 5.035402e+01 5.135027e+01 4.820758e+01
#> [1246] 1.187985e+01 4.987588e+01 5.033080e+01 5.093595e+01 4.341364e+01
#> [1251] 4.978788e+01 5.147486e+01 4.847653e+01 4.091481e+01 5.562821e+01
#> [1256] 5.401485e+01 4.576801e+01 4.051462e+01 6.869788e+00 6.874569e+00
#> [1261] 6.879344e+00 6.884111e+00 6.888871e+00 6.893625e+00 6.898371e+00
#> [1266] 7.117086e+00 7.121577e+00 7.126060e+00 3.990537e+01 3.980461e+01
#> [1271] 3.970403e+01 3.960362e+01 3.950339e+01 3.940333e+01 7.157179e+00
#> [1276] 3.920375e+01 7.165982e+00 3.946838e+01 7.390613e+00 7.394711e+00
#> [1281] 7.398797e+00 7.402871e+00 7.406933e+00 7.410983e+00 7.415020e+00
#> [1286] 7.419044e+00 7.423056e+00 7.427054e+00 7.431039e+00 1.091380e+00
#> [1291] 1.093212e+00 1.095048e+00 1.096888e+00 1.098733e+00 1.100581e+00
#> [1296] 1.102434e+00 1.104291e+00 1.106151e+00 1.108016e+00 1.109885e+00
#> [1301] 1.142590e+00 1.144468e+00 1.146349e+00 1.148235e+00 1.150125e+00
#> [1306] 1.152018e+00 1.153916e+00 1.155818e+00 1.157723e+00 1.159633e+00
#> [1311] 1.161546e+00 1.163463e+00 1.198240e+00 3.339520e+00 1.202092e+00
#> [1316] 1.204024e+00 1.205959e+00 1.207898e+00 1.209842e+00 1.812048e+00
#> [1321] 4.649969e+00 3.094270e+00 1.217652e+00 1.219614e+00 3.676963e+00
#> [1326] 1.253383e+00 1.255354e+00 1.257327e+00 1.259305e+00 1.261286e+00
#> [1331] 1.263271e+00 1.265259e+00 1.267251e+00 1.269246e+00 1.271245e+00
#> [1336] 1.273247e+00 1.266164e+00 1.268174e+00 1.270189e+00 1.272206e+00
#> [1341] 2.095793e+00 1.276252e+00 1.278280e+00 1.280312e+00 1.282347e+00
#> [1346] 1.284385e+00 1.286427e+00 1.288473e+00 1.316895e+00 1.318942e+00
#> [1351] 1.320993e+00 1.323046e+00 1.325103e+00 1.327163e+00 1.329227e+00
#> [1356] 1.331293e+00 1.333363e+00 1.335435e+00 1.337511e+00 1.339590e+00
#> [1361] 1.368664e+00 1.370742e+00 1.372823e+00 1.374907e+00 1.376994e+00
#> [1366] 1.379084e+00 1.381177e+00 1.383273e+00 1.385372e+00 1.387473e+00
#> [1371] 1.389577e+00 1.391684e+00 1.445866e+00 1.447961e+00 1.450058e+00
#> [1376] 1.452158e+00 1.454260e+00 1.456365e+00 4.139094e+00 1.460582e+00
#> [1381] 1.462693e+00 1.464808e+00 1.466924e+00 1.469043e+00 1.505696e+00
#> [1386] 1.507804e+00 1.239151e+01 1.512027e+00 1.514142e+00 1.232057e+01
#> [1391] 1.518377e+00 1.520497e+00 1.224967e+01 1.524743e+00 1.220243e+01
#> [1396] 1.217882e+01 1.225722e+01 1.569086e+00 1.571200e+00 1.573316e+00
#> [1401] 1.575433e+00 1.577552e+00 1.579672e+00 1.581794e+00 1.583917e+00
#> [1406] 1.203915e+01 1.201498e+01 1.590293e+00 1.206348e+01 1.203870e+01
#> [1411] 1.201393e+01 1.198918e+01 1.637435e+00 1.639545e+00 1.191503e+01
#> [1416] 1.189035e+01 1.186569e+01 1.184104e+01 1.181642e+01 1.652224e+00
#> [1421] 1.691741e+00 1.693830e+00 1.695920e+00 1.698010e+00 4.464835e+00
#> [1426] 1.702191e+00 1.704282e+00 1.706373e+00 1.708464e+00 1.710555e+00
#> [1431] 1.712647e+00 2.700090e+00 1.755110e+00 1.162086e+01 1.159538e+01
#> [1436] 1.156992e+01 1.763347e+00 1.151909e+01 1.149372e+01 1.146838e+01
#> [1441] 1.771576e+00 1.773631e+00 1.775686e+00 1.777741e+00 1.818044e+00
#> [1446] 1.402236e+01 1.137254e+01 1.134687e+01 1.376489e+01 1.129564e+01
#> [1451] 1.388988e+01 1.404710e+01 1.121907e+01 1.119361e+01 3.049415e+00
#> [1456] 1.114281e+01 8.955712e+01 7.530554e+01 8.144887e+01 5.309876e+01
#> [1461] 6.832880e+01 5.289134e+01 5.878031e+00 7.635196e+01 5.730451e+01
#> [1466] 5.247624e+01 7.354524e+01 6.787139e+01 6.430874e+01 6.501487e+01
#> [1471] 5.269051e+01 6.098096e+00 5.247578e+01 5.236842e+01 5.226107e+01
#> [1476] 5.215372e+01 1.888431e+01 2.293850e+01 6.132084e+00 6.520912e+00
#> [1481] 6.892792e+00 1.307990e+01 1.187232e+01 1.265052e+01 1.372159e+01
#> [1486] 1.380856e+01 1.498554e+01 1.535184e+01 1.660365e+01 1.856883e+01
#> [1491] 1.565783e+01 1.867054e+01 1.901678e+01 1.124188e+01 8.995530e+00
#> [1496] 8.664295e+00 4.460653e+00 2.735724e+00 1.524642e+00 1.550124e+00
#> [1501] 1.080680e+00 9.646213e+00 6.610047e-01 2.312276e+01 3.462528e+00
#> [1506] 3.467975e+00 1.115894e+01 3.478907e+00 3.484392e+00 3.489888e+00
#> [1511] 3.495398e+00 3.500919e+00 3.506453e+00 3.511998e+00 3.565919e+00
#> [1516] 4.157283e+01 3.577070e+00 3.582664e+00 3.588270e+00 3.593887e+00
#> [1521] 4.861429e+00 4.700711e+00 4.586508e+00 4.591244e+00 4.741153e+00
#> [1526] 4.739986e+00 4.701127e+00 3.871134e+00 3.875161e+00 1.702732e+01
#> [1531] 1.938158e+01 2.181456e+01 2.581255e+01 2.984405e+01 3.432258e+01
#> [1536] 3.468999e+01 3.044692e+01 2.864099e+01 2.531910e+01 1.975603e+01
#> [1541] 2.009645e+01 1.701720e+01 1.730351e+01 1.647261e+01 1.765425e+01
#> [1546] 1.738992e+01 1.421266e+01 1.423279e+01 9.393116e+00 8.126788e+00
#> [1551] 4.013288e+00 4.019269e+00 4.025262e+00 4.031265e+00 4.037278e+00
#> [1556] 4.043302e+00 6.024225e+00 4.055380e+00 4.061435e+00 4.067500e+00
#> [1561] 4.199921e+00 4.205977e+00 4.212044e+00 4.218120e+00 4.224206e+00
#> [1566] 4.230302e+00 4.236407e+00 5.450838e+00 4.248646e+00 4.254779e+00
#> [1571] 4.260922e+00 4.267074e+00 6.550176e+00 4.431981e+00 4.438113e+00
#> [1576] 4.444254e+00 4.450404e+00 4.456562e+00 4.462729e+00 4.468903e+00
#> [1581] 4.475087e+00 4.481278e+00 4.487478e+00 4.493685e+00 4.127128e+00
#> [1586] 4.133469e+00 4.139819e+00 4.146179e+00 4.152547e+00 4.158924e+00
#> [1591] 4.165311e+00 4.171706e+00 4.178110e+00 4.184523e+00 4.190945e+00
#> [1596] 4.197375e+00 8.519636e+00 3.974260e+00 3.979672e+00 3.985095e+00
#> [1601] 9.841140e+00 6.018769e+00 1.259934e+01 7.744799e+00 4.012381e+00
#> [1606] 7.759487e+00 4.023376e+00 3.169934e+00 3.175486e+00 3.181051e+00
#> [1611] 3.186629e+00 6.822377e+00 8.672936e+00 3.203438e+00 3.209066e+00
#> [1616] 3.214707e+00 3.220361e+00 3.226027e+00 3.231706e+00 3.304365e+00
#> [1621] 3.310075e+00 3.315798e+00 3.321533e+00 3.327281e+00 3.333041e+00
#> [1626] 3.338813e+00 3.344598e+00 3.350396e+00 3.356205e+00 3.362027e+00
#> [1631] 3.367862e+00 3.440989e+00 3.446851e+00 3.452724e+00 3.458610e+00
#> [1636] 3.464508e+00 3.470419e+00 3.476341e+00 3.482275e+00 3.488221e+00
#> [1641] 3.494179e+00 3.500150e+00 3.506132e+00 3.380596e+00 3.386030e+00
#> [1646] 3.391476e+00 3.396935e+00 3.402406e+00 3.407889e+00 3.413385e+00
#> [1651] 3.418893e+00 3.424414e+00 1.385288e+01 1.150251e+01 1.774052e+01
#> [1656] 5.695190e+01 7.179239e+00 1.430452e+01 5.763438e+01 5.196549e+01
#> [1661] 5.653564e+01 9.168067e+00 1.191741e+01 1.067342e+01 5.622891e+01
#> [1666] 9.417127e+00 2.985819e+01 2.987197e+01 1.484896e+00 1.489165e+00
#> [1671] 2.991200e+01 2.992490e+01 2.993758e+01 1.506369e+00 1.510701e+00
#> [1676] 1.515045e+00 1.519402e+00 1.541670e+00 1.546082e+00 1.550506e+00
#> [1681] 1.554943e+00 1.559393e+00 1.563855e+00 1.568329e+00 1.572817e+00
#> [1686] 1.577317e+00 3.021832e+01 3.022697e+01 3.023539e+01 1.613645e+00
#> [1691] 3.037365e+01 3.038071e+01 3.038755e+01 1.632097e+00 3.040055e+01
#> [1696] 3.040671e+01 1.646072e+00 1.650756e+00 2.152357e+00 4.703237e+00
#> [1701] 8.460529e+01 1.807899e+02 2.337824e+02 2.493471e+02 2.698470e+01
#> [1706] 2.594240e+01 2.420747e+02 2.386548e+02 2.352832e+02 1.916755e+02
#> [1711] 1.928149e+02 6.014103e+01 3.353999e+00 5.168847e+01 3.344149e+00
#> [1716] 5.096031e+01 3.452899e+00 5.197831e+01 4.686417e+01 3.050516e+00
#> [1721] 3.060195e+00 2.644076e+00 2.770044e+00 3.169899e+00 3.263812e+00
#> [1726] 3.301591e+00 3.782794e+00 3.793781e+00 3.873264e+00 2.319543e+00
#> [1731] 2.066244e+00 2.054727e+00 2.027138e+00 2.032842e+00 3.264431e+01
#> [1736] 2.168520e+00 3.500823e+00 4.965470e+01 3.549832e+00 3.959908e+00
#> [1741] 4.006787e+00 4.054230e+00 4.065860e+00 4.077516e+00 4.089197e+00
#> [1746] 2.123065e+00 1.975107e+00 1.980577e+00 1.986061e+00 1.660492e+00
#> [1751] 1.665017e+00 1.669554e+00 1.674104e+00 1.678667e+00 1.683243e+00
#> [1756] 7.337294e+00 2.551733e+00 1.697048e+00 1.701676e+00 1.706316e+00
#> [1761] 1.711262e+00 1.715929e+00 2.230418e+00 1.725302e+00 5.236691e+00
#> [1766] 6.369050e+00 1.739458e+00 1.744203e+00 1.748961e+00 1.753732e+00
#> [1771] 1.758517e+00 1.763314e+00 4.314233e+00 1.743679e+00 6.327602e+00
#> [1776] 2.636689e+00 3.595679e+00 1.212095e+01 1.065023e+01 9.061493e+00
#> [1781] 1.777530e+00 5.073742e+00 1.787321e+00 1.792236e+00 1.821734e+00
#> [1786] 2.742754e+00 5.890186e+00 4.654857e+00 3.934270e+00 1.846747e+00
#> [1791] 5.141512e+00 4.431962e+00 5.164208e+00 2.413621e+00 1.191046e+00
#> [1796] 1.192731e+00 4.468590e-01 2.719409e-01 2.060492e-01 1.902845e-01
#> [1801] 1.363023e-01 7.439223e-02 2.941995e-02 2.507984e-02 2.450191e-02
#> [1806] 2.470942e-02 2.394815e-02 2.375790e-02 2.469012e-02 2.513487e-02
#> [1811] 2.723593e-02 2.636972e-02 2.865874e-02 2.866145e-02 2.863045e-02
#> [1816] 2.621685e-02 2.632769e-02 2.564292e-02 2.472458e-02 2.581516e-02
#> [1821] 1.798680e+00 1.803378e+00 1.808089e+00 1.812814e+00 1.817551e+00
#> [1826] 1.822302e+00 1.827066e+00 1.831843e+00 1.836633e+00 1.841436e+00
#> [1831] 1.846252e+00 1.883691e+00 1.888571e+00 1.893464e+00 1.898370e+00
#> [1836] 1.903290e+00 1.908223e+00 1.913169e+00 1.918129e+00 1.923102e+00
#> [1841] 1.928088e+00 1.933088e+00 1.938101e+00 1.976821e+00 1.981897e+00
#> [1846] 1.986987e+00 1.992091e+00 1.997208e+00 2.002338e+00 2.007482e+00
#> [1851] 2.012639e+00 2.017810e+00 2.022995e+00 2.028193e+00 2.033404e+00
#> [1856] 1.329622e+01 1.328107e+01 1.326586e+01 1.325060e+01 1.323530e+01
#> [1861] 1.073361e+00 1.075211e+00 1.077066e+00 1.078925e+00 1.080788e+00
#> [1866] 1.082655e+00 1.114913e+00 1.116790e+00 1.118671e+00 1.120556e+00
#> [1871] 1.122446e+00 1.124339e+00 1.126236e+00 1.128137e+00 1.130042e+00
#> [1876] 1.131952e+00 1.133865e+00 1.135782e+00 1.104739e+00 1.106663e+00
#> [1881] 1.108591e+00 1.110523e+00 1.112458e+00 1.114398e+00 1.116342e+00
#> [1886] 1.118290e+00 1.120242e+00 1.277568e+01 1.124158e+00 1.126122e+00
#> [1891] 1.155062e+00 1.156896e+00 1.158734e+00 1.160576e+00 1.162421e+00
#> [1896] 1.164271e+00 1.166125e+00 1.167983e+00 1.169844e+00 1.171710e+00
#> [1901] 1.173579e+00 1.205338e+00 1.207214e+00 1.209094e+00 1.210978e+00
#> [1906] 1.212866e+00 1.214757e+00 1.216653e+00 1.218552e+00 1.220455e+00
#> [1911] 1.222362e+00 1.224273e+00 1.226187e+00 1.218993e+00 1.220915e+00
#> [1916] 1.222842e+00 1.224772e+00 1.226706e+00 1.228644e+00 1.230586e+00
#> [1921] 1.232531e+00 1.234480e+00 1.236433e+00 1.238390e+00 1.240350e+00
#> [1926] 4.027574e-01 4.040045e-01 4.052553e-01 9.051823e+00 1.048082e+01
#> [1931] 1.048513e+01 9.073133e+00 4.115655e-01 4.128389e-01 1.534468e+01
#> [1936] 1.574329e+01 1.580036e+01 4.235858e-01 4.248908e-01 4.261996e-01
#> [1941] 4.275123e-01 4.288288e-01 4.301492e-01 4.314735e-01 4.328017e-01
#> [1946] 4.341337e-01 4.354697e-01 4.368095e-01 4.439485e-01 4.453091e-01
#> [1951] 4.466736e-01 4.480420e-01 4.494144e-01 4.507908e-01 4.521711e-01
#> [1956] 4.535555e-01 4.549438e-01 4.563361e-01 4.577325e-01 4.591328e-01
#> [1961] 4.335089e-01 4.348230e-01 4.361410e-01 4.374629e-01 1.065505e+00
#> [1966] 4.401183e-01 4.414518e-01 8.063776e-01 1.174597e+00 4.454759e-01
#> [1971] 4.468251e-01 7.764799e-01 7.357982e-01 3.776546e-01 3.788441e-01
#> [1976] 1.227790e+00 3.812338e-01 3.824340e-01 1.046221e+00 4.995068e-01
#> [1981] 3.860566e-01 3.872714e-01 3.939545e-01 3.951899e-01 3.964289e-01
#> [1986] 3.976716e-01 3.989181e-01 4.001683e-01 4.014221e-01 4.026798e-01
#> [1991] 8.957273e+00 8.964287e+00 4.064751e-01 4.077478e-01 4.147361e-01
#> [1996] 4.160299e-01 4.173275e-01 4.186290e-01 4.199342e-01 4.212433e-01
#> [2001] 4.225563e-01 4.238731e-01 4.251938e-01 4.265183e-01 4.278467e-01
#> [2006] 4.291790e-01 4.364775e-01 4.378316e-01 4.391896e-01 4.405515e-01
#> [2011] 4.419173e-01 4.432872e-01 4.446609e-01 4.460387e-01 4.474204e-01
#> [2016] 4.488061e-01 4.501957e-01 4.515894e-01 6.584693e+00 2.736263e+00
#> [2021] 2.741603e+00 2.746957e+00 4.610454e+00 2.757703e+00 2.763096e+00
#> [2026] 1.336121e+01 2.773922e+00 2.779355e+00 1.108113e+01 2.636560e+00
#> [2031] 3.679688e+01 3.677091e+01 4.463351e+01 9.579319e+00 2.663783e+00
#> [2036] 4.456868e+00 3.663807e+01 3.661091e+01 5.980979e+00 2.691340e+00
#> [2041] 2.696891e+00 2.534972e+00 3.562036e+01 5.096627e+01 3.557327e+01
#> [2046] 2.557064e+00 2.562621e+00 2.618069e+00 2.623814e+00 3.158650e+00
#> [2051] 4.657586e+00 4.367351e+00 7.837463e+01 1.411316e+01 1.985251e+01
#> [2056] 2.847747e+01 3.549562e+01 2.979293e+02 2.725932e+02 2.898683e+02
#> [2061] 1.252757e+02 1.860903e+02 1.211443e+01 1.010764e+02 7.560157e+01
#> [2066] 7.284762e+01 5.857499e+00 5.872304e+00 6.170835e+00 8.842407e+01
#> [2071] 6.763727e+00 6.471807e+00 1.030958e+01 1.469762e+01 1.199758e+02
#> [2076] 1.368469e+01 1.007608e+02 1.033486e+01 6.398063e+00 6.272857e+00
#> [2081] 2.790204e+00 3.420401e+01 3.417566e+01 3.414713e+01 3.411841e+01
#> [2086] 2.699182e+00 2.705228e+00 3.403122e+01 2.717360e+00 3.456025e+01
#> [2091] 3.452639e+01 3.449238e+01 3.445820e+01 4.124569e+01 4.870380e+01
#> [2096] 3.741839e+01 5.056167e+01 4.376504e+01 2.936945e+00 4.952161e+01
#> [2101] 3.881572e+01 5.023921e+01 4.845200e+01 5.245231e+01 4.836596e+01
#> [2106] 4.995665e+01 3.474507e+01 3.470299e+01 4.918648e+01 4.945952e+01
#> [2111] 4.894345e+01 4.325096e+01 1.778424e+01 3.487643e+00 3.494194e+00
#> [2116] 3.500756e+00 3.507329e+00 3.513913e+00 3.520507e+00 3.527113e+00
#> [2121] 3.533728e+00 3.540355e+00 3.546992e+00 3.553639e+00 3.560297e+00
#> [2126] 3.502253e+01 1.736499e+01 3.753334e+00 3.760022e+00 3.766719e+00
#> [2131] 3.773426e+00 3.780142e+00 3.786868e+00 3.793603e+00 3.800347e+00
#> [2136] 3.807101e+00 3.813863e+00 3.823085e+00 3.829865e+00 3.836654e+00
#> [2141] 3.843452e+00 3.850259e+00 1.435155e+01 1.905084e+01 9.746870e+00
#> [2146] 3.877571e+00 3.884420e+00 3.891277e+00 3.898143e+00 4.187658e+00
#> [2151] 4.194462e+00 4.201273e+00 1.461626e+01 4.214915e+00 4.221745e+00
#> [2156] 4.228582e+00 4.235425e+00 4.242274e+00 4.249130e+00 4.255991e+00
#> [2161] 4.262858e+00 4.321937e+00 4.328794e+00 4.335656e+00 4.342524e+00
#> [2166] 4.349397e+00 4.356275e+00 4.363159e+00 4.370047e+00 4.376939e+00
#> [2171] 4.383837e+00 4.390738e+00 4.397645e+00 4.452768e+00 4.459659e+00
#> [2176] 4.466553e+00 4.473452e+00 4.480354e+00 4.487260e+00 4.494169e+00
#> [2181] 4.501081e+00 4.507997e+00 4.514915e+00 4.521837e+00 4.528762e+00
#> [2186] 3.508206e-01 3.519414e-01 3.530656e-01 3.541932e-01 3.553243e-01
#> [2191] 3.564588e-01 3.575968e-01 3.587383e-01 3.598832e-01 3.610317e-01
#> [2196] 3.621836e-01 3.672872e-01 3.684563e-01 3.696290e-01 3.708052e-01
#> [2201] 3.719849e-01 3.731683e-01 3.743552e-01 3.755457e-01 3.767398e-01
#> [2206] 1.713185e+01 8.716367e+00 8.724320e+00 1.100168e+01 1.273503e+01
#> [2211] 8.786771e+00 1.698325e+01 1.750201e+01 8.809211e+00 1.203169e+00
#> [2216] 5.113227e-01 3.955359e-01 3.967880e-01 3.980438e-01 5.177135e-01
#> [2221] 4.048416e-01 4.061193e-01 4.074008e-01 4.086861e-01 4.099752e-01
#> [2226] 4.112680e-01 4.125647e-01 4.138652e-01 4.151695e-01 4.164777e-01
#> [2231] 4.177896e-01 4.191054e-01 4.248981e-01 7.130321e-01 9.019337e+00
#> [2236] 1.240485e+01 1.348198e+01 4.316099e-01 1.239243e+01 1.531212e+01
#> [2241] 1.238370e+01 8.949935e-01 2.642074e+00 1.868309e+00 4.458244e-01
#> [2246] 4.472174e-01 4.486144e-01 4.500153e-01 4.514203e-01 4.528293e-01
#> [2251] 4.542422e-01 4.556592e-01 4.570803e-01 4.585054e-01 4.599345e-01
#> [2256] 4.613676e-01 4.676412e-01 7.038068e-01 4.705510e-01 1.649309e+00
#> [2261] 4.734772e-01 4.749464e-01 4.764197e-01 4.778972e-01 2.023511e+00
#> [2266] 1.550668e+01 2.571734e+00 1.440586e+01 9.249966e+00 1.044237e+01
#> [2271] 9.255151e+00 9.257634e+00 1.326310e+01 1.515305e+01 1.186356e+00
#> [2276] 1.110447e+01 1.999798e+00 5.034070e-01 1.523010e+01 1.414036e+01
#> [2281] 5.132222e-01 5.147968e-01 5.163757e-01 5.179588e-01 5.195462e-01
#> [2286] 5.211379e-01 5.227338e-01 5.243340e-01 5.259385e-01 5.275473e-01
#> [2291] 5.291603e-01 5.307776e-01 5.377172e-01 5.393551e-01 9.684929e-01
#> [2296] 8.094926e-01 1.667653e+00 8.141820e-01 5.476093e-01 7.075228e-01
#> [2301] 5.509413e-01 5.526138e-01 5.542906e-01 5.559718e-01 7.232746e-01
#> [2306] 5.635258e-01 1.008582e+00 5.669370e-01 5.686491e-01 1.448720e+00
#> [2311] 9.427641e-01 5.738118e-01 5.755414e-01 5.772754e-01 1.031072e+00
#> [2316] 5.807565e-01 8.739660e-01 5.898652e-01 9.355120e+00 9.353379e+00
#> [2321] 9.351569e+00 9.349688e+00 5.987488e-01 6.005387e-01 6.023330e-01
#> [2326] 6.041317e-01 6.059348e-01 6.077424e-01 6.153629e-01 2.129409e+00
#> [2331] 6.190241e-01 6.208613e-01 6.227029e-01 8.014013e-01 6.263994e-01
#> [2336] 6.282542e-01 6.301135e-01 6.319771e-01 8.128858e-01 6.357177e-01
#> [2341] 6.468695e-01 6.487693e-01 6.506735e-01 6.525821e-01 6.544951e-01
#> [2346] 6.564125e-01 6.583343e-01 6.602605e-01 6.621911e-01 6.641260e-01
#> [2351] 6.660653e-01 6.680091e-01 6.766051e-01 6.785703e-01 6.805399e-01
#> [2356] 6.825138e-01 6.844920e-01 6.864747e-01 6.884616e-01 6.904529e-01
#> [2361] 6.924486e-01 6.944486e-01 6.964529e-01 6.984615e-01 7.734890e-01
#> [2366] 7.760603e-01 7.786399e-01 7.812277e-01 7.838238e-01 7.864283e-01
#> [2371] 7.890411e-01 7.916622e-01 7.942918e-01 7.969297e-01 2.822581e+00
#> [2376] 2.353278e+00 2.506233e+00 2.315645e+00 8.197855e-01 8.225031e-01
#> [2381] 8.252294e-01 8.279643e-01 8.307079e-01 1.407967e+00 1.830755e+00
#> [2386] 8.389912e-01 8.417698e-01 8.536247e-01 8.564481e-01 8.592805e-01
#> [2391] 8.621218e-01 8.649720e-01 8.678313e-01 8.706996e-01 1.323324e+00
#> [2396] 8.764634e-01 1.613032e+00 8.822635e-01 1.150727e+00 8.967739e-01
#> [2401] 8.997318e-01 1.366706e+00 1.177127e+00 9.086613e-01 9.116564e-01
#> [2406] 9.146609e-01 9.176749e-01 9.206982e-01 9.237310e-01 9.267733e-01
#> [2411] 9.298250e-01 9.423270e-01 9.454256e-01 9.485339e-01 9.516518e-01
#> [2416] 9.547794e-01 9.579167e-01 9.610638e-01 9.642206e-01 9.673871e-01
#> [2421] 9.705635e-01 9.737497e-01 9.769457e-01 9.897810e-01 9.930249e-01
#> [2426] 9.962788e-01 9.995428e-01 1.002817e+00 1.006101e+00 1.009395e+00
#> [2431] 1.012699e+00 1.016013e+00 1.019338e+00 1.022673e+00 1.026017e+00
#> [2436] 1.068545e+00 8.239285e-01 8.266512e-01 2.113462e+00 8.321228e-01
#> [2441] 8.348716e-01 1.539172e+00 8.403955e-01 8.431707e-01 8.459546e-01
#> [2446] 8.487474e-01 8.561505e-01 8.589746e-01 8.618077e-01 8.646497e-01
#> [2451] 8.675007e-01 8.703607e-01 8.732297e-01 8.761078e-01 8.789950e-01
#> [2456] 8.818913e-01 8.847967e-01 8.877113e-01 8.906350e-01 8.935680e-01
#> [2461] 8.965102e-01 8.994616e-01 9.024224e-01 9.053924e-01 9.083717e-01
#> [2466] 9.113604e-01 9.143584e-01 9.173658e-01 9.203827e-01 9.234090e-01
#> [2471] 1.917446e+00 1.922272e+00 5.007334e+01 5.342128e+01 5.835426e+01
#> [2476] 7.619893e+00 3.998000e+00 6.438671e+00 1.956427e+00 7.438880e+00
#> [2481] 1.966305e+00 4.337693e+01 4.926854e+00 6.366822e+00 6.106396e+00
#> [2486] 1.998959e+00 7.557228e+00 2.009039e+00 6.909996e+00 6.067684e+00
#> [2491] 2.024260e+00 3.924902e+00 2.034475e+00 6.594269e+00 5.939483e+00
#> [2496] 6.350383e+00 2.061978e+00 2.067166e+00 2.072368e+00 5.887230e+00
#> [2501] 4.813279e+00 5.140059e+00 8.846605e+00 2.098581e+00 4.853554e+00
#> [2506] 4.999856e+01 4.909213e+01 4.733697e+01 7.294296e+00 4.896420e+01
#> [2511] 5.071184e+01 5.420208e+00 2.788843e+00 4.862026e+01 7.215904e+00
#> [2516] 9.963195e+00 2.179976e+00 2.206332e+00 4.613167e+01 7.718349e+00
#> [2521] 9.162346e+00 4.943846e+01 4.328619e+01 1.134425e+01 1.293504e+01
#> [2526] 5.471744e+00 7.429812e+00 9.481939e+00 3.943571e+01 1.070997e+01
#> [2531] 7.143546e+00 3.811785e+01 3.281158e+01 2.327875e+00 3.277472e+01
#> [2536] 3.275599e+01 2.345173e+00 4.944081e+00 5.686008e+00 3.267906e+01
#> [2541] 2.368428e+00 2.415486e+00 2.421382e+00 6.142218e+00 2.433215e+00
#> [2546] 2.439152e+00 7.257553e+00 4.319865e+01 8.234185e+00 3.955973e+01
#> [2551] 5.911149e+00 3.740273e+01 4.949198e+00 3.759559e+00 8.936623e+00
#> [2556] 3.263687e+01 4.583455e+01 4.405166e+01 1.358251e+01 3.253508e+01
#> [2561] 5.958948e+00 3.415883e+00 3.507515e+00 1.983033e+01 1.586425e+01
#> [2566] 1.997378e+01 5.062274e+01 1.179025e+01 7.030415e+00 4.606452e+01
#> [2571] 3.928502e+00 3.249230e+00 3.938728e+00 4.727858e+00 7.407089e+00
#> [2576] 1.344091e+01 1.401775e+01 8.762777e+00 7.014630e+01 3.860443e+03
#> [2581] 4.298295e+00 3.587612e+00 1.316970e+01 3.887841e+00 3.340284e+00
#> [2586] 5.437331e+01 9.453556e+00 3.643649e+01 2.504399e+00 2.822404e+00
#> [2591] 2.860300e+00 3.018780e+00 2.633072e+00 2.673848e+00 2.662230e+00
#> [2596] 2.661412e+00 2.776794e+00 2.861208e+00 2.729651e+00 2.728715e+00
#> [2601] 2.821100e+00 2.950792e+00 3.009762e+00 2.793026e+00 2.596218e+00
#> [2606] 2.577997e+00 2.557885e+00 2.565554e+00 2.648672e+00 2.867702e+00
#> [2611] 3.044895e+00 3.209299e+00 3.147390e+00 3.868688e-01 3.880790e-01
#> [2616] 3.892928e-01 3.905103e-01 1.457970e+00 3.929562e-01 3.941846e-01
#> [2621] 3.954168e-01 3.966526e-01 3.978922e-01 3.991354e-01 4.191626e-01
#> [2626] 4.204567e-01 4.217546e-01 4.230564e-01 4.243620e-01 4.256715e-01
#> [2631] 4.269848e-01 4.283020e-01 4.296230e-01 4.309479e-01 4.322767e-01
#> [2636] 4.336094e-01 4.266431e-01 4.279647e-01 4.292902e-01 4.306195e-01
#> [2641] 4.319527e-01 4.332899e-01 4.346309e-01 4.359759e-01 4.373247e-01
#> [2646] 4.386775e-01 4.400342e-01 4.413949e-01 4.487441e-01 6.773287e-01
#> [2651] 4.515124e-01 6.813552e-01 4.542966e-01 4.556948e-01 4.570969e-01
#> [2656] 4.585031e-01 4.599133e-01 4.613276e-01 4.627458e-01 4.641682e-01
#> [2661] 4.719760e-01 4.734207e-01 4.748695e-01 4.763223e-01 4.777792e-01
#> [2666] 4.792403e-01 4.807055e-01 4.821748e-01 4.836482e-01 4.851258e-01
#> [2671] 4.866075e-01 4.880933e-01 4.964028e-01 4.979118e-01 4.994250e-01
#> [2676] 5.009424e-01 5.024640e-01 7.554984e-01 5.055198e-01 5.070541e-01
#> [2681] 5.085925e-01 5.101352e-01 5.116821e-01 5.132332e-01 5.219764e-01
#> [2686] 5.235513e-01 9.448869e-01 7.882901e-01 5.283017e-01 5.298938e-01
#> [2691] 5.314901e-01 5.330907e-01 5.346957e-01 5.363049e-01 5.379184e-01
#> [2696] 5.395363e-01 5.510448e-01 5.526917e-01 5.543430e-01 1.800399e+00
#> [2701] 5.576585e-01 5.593229e-01 5.609915e-01 5.626646e-01 5.643420e-01
#> [2706] 5.660238e-01 5.677100e-01 5.694006e-01 5.784813e-01 5.801954e-01
#> [2711] 5.819139e-01 5.836368e-01 5.853641e-01 5.870958e-01 5.888320e-01
#> [2716] 5.905725e-01 5.923175e-01 5.940669e-01 5.958207e-01 5.975789e-01
#> [2721] 6.070417e-01 6.088236e-01 6.106100e-01 6.124009e-01 6.141962e-01
#> [2726] 6.159959e-01 6.178001e-01 6.196087e-01 6.214218e-01 6.232393e-01
#> [2731] 6.250612e-01 6.268877e-01 4.760047e-01 4.774020e-01 4.788032e-01
#> [2736] 4.802086e-01 4.816180e-01 4.830314e-01 4.844489e-01 4.858705e-01
#> [2741] 4.872961e-01 4.887258e-01 4.901597e-01 4.989295e-01 5.003848e-01
#> [2746] 5.018442e-01 9.773258e+00 9.776460e+00 9.779589e+00 9.782644e+00
#> [2751] 9.785624e+00 9.788531e+00 5.121764e-01 9.794121e+00 5.151660e-01
#> [2756] 9.849085e+00 1.610095e+00 1.476030e+00 5.287573e-01 5.302885e-01
#> [2761] 5.318241e-01 5.333638e-01 5.349079e-01 5.364562e-01 5.380087e-01
#> [2766] 5.395656e-01 5.411267e-01 5.502477e-01 5.518304e-01 5.534173e-01
#> [2771] 5.550086e-01 5.566043e-01 5.582042e-01 5.598085e-01 5.614171e-01
#> [2776] 5.630301e-01 5.646474e-01 5.662691e-01 5.678951e-01 5.770006e-01
#> [2781] 5.786478e-01 5.802994e-01 5.819554e-01 5.836158e-01 5.852806e-01
#> [2786] 5.869497e-01 5.886233e-01 5.903013e-01 5.919837e-01 5.936705e-01
#> [2791] 5.953617e-01 6.045577e-01 6.062699e-01 6.079866e-01 6.097076e-01
#> [2796] 6.114332e-01 6.131631e-01 6.148975e-01 6.166364e-01 6.183797e-01
#> [2801] 6.201275e-01 6.218797e-01 6.236364e-01 1.122200e+00 1.124033e+00
#> [2806] 1.125871e+00 1.127712e+00 1.129558e+00 1.131407e+00 1.133261e+00
#> [2811] 1.135119e+00 1.136981e+00 1.138846e+00 1.140716e+00 1.175453e+00
#> [2816] 1.177330e+00 1.179212e+00 1.181097e+00 1.182986e+00 1.184879e+00
#> [2821] 1.186776e+00 1.188677e+00 1.190582e+00 1.192491e+00 1.194403e+00
#> [2826] 1.196320e+00 1.228106e+00 1.230028e+00 1.231953e+00 1.233883e+00
#> [2831] 1.235816e+00 1.237753e+00 1.239694e+00 1.241639e+00 1.243587e+00
#> [2836] 1.245539e+00 1.247494e+00 1.249454e+00 1.242314e+00 1.244281e+00
#> [2841] 1.246252e+00 1.248227e+00 1.250206e+00 1.252188e+00 1.254174e+00
#> [2846] 1.256163e+00 1.258156e+00 1.260153e+00 1.262153e+00 1.264156e+00
#> [2851] 1.292589e+00 1.294596e+00 1.296606e+00 1.298620e+00 1.300637e+00
#> [2856] 1.302658e+00 1.304682e+00 1.306709e+00 1.308740e+00 1.310773e+00
#> [2861] 1.312811e+00 1.314851e+00 1.343961e+00 1.346002e+00 1.348047e+00
#> [2866] 1.350095e+00 1.352146e+00 1.354200e+00 1.356257e+00 1.358317e+00
#> [2871] 1.360380e+00 1.362446e+00 1.364516e+00 1.366588e+00 1.420931e+00
#> [2876] 1.422994e+00 1.425060e+00 1.427128e+00 1.429200e+00 1.431274e+00
#> [2881] 1.433350e+00 1.435430e+00 1.437512e+00 1.439596e+00 1.441684e+00
#> [2886] 1.443773e+00 3.860143e-01 3.872225e-01 3.884342e-01 3.896497e-01
#> [2891] 3.908687e-01 3.920915e-01 3.933179e-01 3.945480e-01 3.957818e-01
#> [2896] 3.970192e-01 3.982604e-01 4.051409e-01 4.064028e-01 4.076684e-01
#> [2901] 4.089378e-01 4.102110e-01 4.114879e-01 4.127687e-01 4.140532e-01
#> [2906] 4.153415e-01 4.166337e-01 4.179296e-01 4.192294e-01 4.256744e-01
#> [2911] 4.269938e-01 4.283170e-01 4.296441e-01 4.309751e-01 4.323100e-01
#> [2916] 4.336488e-01 4.349915e-01 4.363381e-01 9.179552e+00 4.390430e-01
#> [2921] 4.404014e-01 4.475639e-01 4.489434e-01 4.503268e-01 4.517143e-01
#> [2926] 4.531058e-01 4.545012e-01 4.559007e-01 4.573042e-01 4.587117e-01
#> [2931] 4.601232e-01 4.615387e-01 4.629583e-01 1.408511e-01 1.413326e-01
#> [2936] 1.418156e-01 1.423003e-01 1.427865e-01 1.432745e-01 1.437640e-01
#> [2941] 1.442552e-01 5.949224e-01 1.452425e-01 1.457386e-01 1.468082e-01
#> [2946] 1.473095e-01 1.478126e-01 1.483173e-01 1.488237e-01 1.493318e-01
#> [2951] 1.498416e-01 1.503531e-01 1.508663e-01 1.513812e-01 1.518978e-01
#> [2956] 1.524162e-01 1.544482e-01 1.549750e-01 1.555036e-01 1.560340e-01
#> [2961] 1.565661e-01 1.571000e-01 1.576357e-01 1.581732e-01 1.587124e-01
#> [2966] 1.592535e-01 1.597963e-01 1.603410e-01 1.454055e+00 1.458263e+00
#> [2971] 1.462482e+00 1.466714e+00 1.470958e+00 1.475214e+00 1.479483e+00
#> [2976] 1.483764e+00 1.488057e+00 1.492363e+00 1.496681e+00 4.021028e+00
#> [2981] 2.970936e+00 1.531947e+00 1.536353e+00 1.540772e+00 1.545203e+00
#> [2986] 1.549646e+00 1.554103e+00 1.558571e+00 1.563053e+00 1.567547e+00
#> [2991] 1.572054e+00 1.599393e+00 1.603964e+00 1.608547e+00 1.613143e+00
#> [2996] 1.617752e+00 1.622374e+00 1.627009e+00 1.631657e+00 1.636317e+00
#> [3001] 1.640991e+00 1.645678e+00 1.650377e+00 1.678261e+00 1.683025e+00
#> [3006] 1.687801e+00 1.692590e+00 1.697393e+00 1.702208e+00 1.707037e+00
#> [3011] 1.711879e+00 1.716735e+00 1.721603e+00 1.726485e+00 1.731379e+00
#> [3016] 1.760432e+00 1.765391e+00 1.770364e+00 1.775350e+00 1.780349e+00
#> [3021] 1.785362e+00 3.066149e+01 1.795428e+00 3.065979e+01 3.065859e+01
#> [3026] 4.766188e+01 3.065552e+01 1.833562e+00 1.838702e+00 1.843855e+00
#> [3031] 1.849022e+00 3.958859e+01 1.859396e+00 1.864603e+00 1.869824e+00
#> [3036] 3.860765e+01 4.160318e+01 3.751119e+01 5.818813e+00 4.818112e+01
#> [3041] 4.478758e+01 2.885788e+00 4.264824e+00 3.711588e+00 4.305481e+01
#> [3046] 1.292741e+01 8.654589e+00 1.964760e+00 8.130101e+00 3.533120e+00
#> [3051] 4.346199e+00 4.051488e+01 2.018035e+00 2.023590e+00 2.029159e+00
#> [3056] 2.034742e+00 2.040338e+00 2.045948e+00 2.051572e+00 2.057210e+00
#> [3061] 2.062861e+00 2.068526e+00 2.074204e+00 2.090181e+00 2.095901e+00
#> [3066] 2.101635e+00 2.107383e+00 2.113145e+00 2.118920e+00 2.124709e+00
#> [3071] 2.130511e+00 2.136328e+00 2.142158e+00 2.148002e+00 2.153859e+00
#> [3076] 2.187955e+00 2.193877e+00 2.199813e+00 2.205763e+00 4.428195e+01
#> [3081] 3.614835e+01 9.266902e+00 2.229699e+00 3.494758e+01 3.910946e+01
#> [3086] 3.045915e+01 2.253853e+00 3.049859e+01 2.294902e+00 2.301038e+00
#> [3091] 2.307187e+00 2.313350e+00 2.319527e+00 2.325716e+00 2.331920e+00
#> [3096] 2.338137e+00 2.344367e+00 2.350610e+00 2.356867e+00 2.393290e+00
#> [3101] 2.399609e+00 2.405942e+00 2.412288e+00 2.418648e+00 2.425020e+00
#> [3106] 2.431406e+00 2.437805e+00 2.444217e+00 2.450642e+00 2.457080e+00
#> [3111] 2.463531e+00 1.044404e+00 1.047736e+00 1.051078e+00 1.054430e+00
#> [3116] 1.057793e+00 6.665721e+00 1.064549e+00 1.067943e+00 1.071347e+00
#> [3121] 5.890845e+00 1.078187e+00 1.091391e+00 1.094862e+00 1.098343e+00
#> [3126] 1.101835e+00 1.105338e+00 1.108852e+00 1.112376e+00 1.115911e+00
#> [3131] 1.119457e+00 1.123014e+00 1.126581e+00 1.130159e+00 1.143722e+00
#> [3136] 1.147347e+00 1.150983e+00 1.154630e+00 1.158288e+00 1.161957e+00
#> [3141] 1.165637e+00 1.169329e+00 1.173031e+00 1.176744e+00 1.180469e+00
#> [3146] 1.184204e+00 1.187164e+00 1.190920e+00 1.194687e+00 1.198466e+00
#> [3151] 1.202255e+00 1.206057e+00 1.209869e+00 1.213693e+00 1.217528e+00
#> [3156] 1.221375e+00 1.225232e+00 1.229102e+00 1.339990e+00 1.343988e+00
#> [3161] 1.347998e+00 1.352020e+00 1.356053e+00 1.360099e+00 1.364156e+00
#> [3166] 1.368225e+00 2.971415e+00 1.376399e+00 1.380505e+00 1.398856e+00
#> [3171] 1.403013e+00 1.407182e+00 1.411363e+00 1.415556e+00 1.419761e+00
#> [3176] 1.423979e+00 1.428208e+00 1.432450e+00 1.436705e+00 1.440971e+00
#> [3181] 1.445250e+00 1.463720e+00 1.468050e+00 1.472393e+00 1.476749e+00
#> [3186] 1.481117e+00 1.485497e+00 1.489890e+00 1.494296e+00 1.498714e+00
#> [3191] 1.503144e+00 1.507587e+00 1.512043e+00 1.329622e+01 1.328107e+01
#> [3196] 1.326586e+01 1.325060e+01 2.297815e+01 1.073361e+00 1.075211e+00
#> [3201] 1.077066e+00 1.078925e+00 1.080788e+00 1.082655e+00 1.114913e+00
#> [3206] 1.116790e+00 1.118671e+00 1.120556e+00 1.122446e+00 1.124339e+00
#> [3211] 6.138480e+00 1.128137e+00 1.130042e+00 1.131952e+00 1.133865e+00
#> [3216] 1.135782e+00 1.104739e+00 1.106663e+00 1.108591e+00 1.110523e+00
#> [3221] 1.112458e+00 1.114398e+00 1.116342e+00 1.118290e+00 1.120242e+00
#> [3226] 1.277568e+01 1.124158e+00 1.126122e+00 1.157908e+00 1.159880e+00
#> [3231] 2.335371e+00 1.163836e+00 1.165819e+00 1.167807e+00 1.169798e+00
#> [3236] 1.171793e+00 1.173792e+00 1.175795e+00 1.177802e+00 1.179812e+00
#> [3241] 1.212648e+00 1.564069e+00 1.216684e+00 1.218707e+00 1.220734e+00
#> [3246] 1.222765e+00 1.224799e+00 1.226837e+00 1.228879e+00 1.230924e+00
#> [3251] 1.232973e+00 1.235025e+00 1.269847e+00 1.271902e+00 1.273961e+00
#> [3256] 1.276023e+00 1.278088e+00 1.280157e+00 1.282229e+00 1.284304e+00
#> [3261] 1.286383e+00 1.288465e+00 1.290550e+00 1.292638e+00 1.324414e+00
#> [3266] 1.326503e+00 1.328595e+00 1.330690e+00 1.332788e+00 1.334889e+00
#> [3271] 1.336994e+00 1.339101e+00 1.341211e+00 1.343324e+00 2.187307e+00
#> [3276] 1.347560e+00 1.340654e+00 1.342781e+00 1.344911e+00 1.347044e+00
#> [3281] 1.349180e+00 1.351319e+00 1.353460e+00 1.355604e+00 1.357751e+00
#> [3286] 1.359901e+00 1.362053e+00 1.364208e+00 1.392512e+00 3.679653e+00
#> [3291] 1.396819e+00 2.257683e+00 1.401136e+00 7.392046e+00 2.437657e+00
#> [3296] 7.376151e+00 4.386304e+00 1.411971e+00 1.414145e+00 1.416322e+00
#> [3301] 1.445186e+00 1.447357e+00 1.449529e+00 1.451703e+00 1.453880e+00
#> [3306] 1.456058e+00 1.458239e+00 1.460421e+00 1.462606e+00 1.464792e+00
#> [3311] 1.466980e+00 1.469170e+00 1.522672e+00 1.524840e+00 1.527010e+00
#> [3316] 1.529181e+00 1.531353e+00 1.533527e+00 1.535702e+00 1.537879e+00
#> [3321] 1.540057e+00 1.542236e+00 1.544416e+00 1.546597e+00 1.582683e+00
#> [3326] 1.584847e+00 1.154483e+01 3.227047e+00 1.591342e+00 1.147494e+01
#> [3331] 1.595676e+00 1.597844e+00 1.140518e+01 1.602182e+00 1.135875e+01
#> [3336] 1.133556e+01 1.139188e+01 1.645913e+00 1.648060e+00 1.650207e+00
#> [3341] 1.652355e+00 1.654502e+00 1.656650e+00 1.658797e+00 1.660945e+00
#> [3346] 1.117907e+01 1.115553e+01 1.667387e+00 1.118366e+01 1.115963e+01
#> [3351] 1.113564e+01 1.111167e+01 1.713662e+00 1.715778e+00 1.103992e+01
#> [3356] 1.101605e+01 1.099221e+01 1.096840e+01 1.094462e+01 1.728457e+00
#> [3361] 1.766884e+00 1.768960e+00 1.771034e+00 1.773106e+00 1.775178e+00
#> [3366] 1.777248e+00 1.779317e+00 1.781384e+00 1.783450e+00 1.785514e+00
#> [3371] 1.787576e+00 1.789637e+00 1.828716e+00 1.072299e+01 1.069867e+01
#> [3376] 1.067438e+01 1.836776e+00 1.062591e+01 1.060173e+01 1.057759e+01
#> [3381] 1.844801e+00 1.846801e+00 1.848799e+00 1.850794e+00 1.889618e+00
#> [3386] 1.049586e+01 1.047149e+01 1.044717e+01 1.042288e+01 1.039864e+01
#> [3391] 1.037443e+01 1.035027e+01 1.032614e+01 1.030206e+01 1.908942e+00
#> [3396] 1.025401e+01 1.715366e+00 1.719963e+00 1.724573e+00 1.729196e+00
#> [3401] 1.733832e+00 1.738481e+00 1.743143e+00 1.747817e+00 1.752505e+00
#> [3406] 1.757206e+00 1.761920e+00 1.737641e+00 1.742343e+00 1.747058e+00
#> [3411] 1.751787e+00 1.756528e+00 1.761283e+00 1.766050e+00 1.770831e+00
#> [3416] 1.775625e+00 1.780432e+00 1.785252e+00 1.790085e+00 1.866335e+00
#> [3421] 1.871285e+00 1.876249e+00 1.881226e+00 1.559396e+00 1.518919e+00
#> [3426] 1.458397e+00 1.450925e+00 1.454084e+00 1.448143e+00 1.450934e+00
#> [3431] 1.454101e+00 1.482318e+00 1.494921e+00 1.490703e+00 1.506609e+00
#> [3436] 1.505287e+00 1.503464e+00 1.511176e+00 1.514532e+00 1.494106e+00
#> [3441] 1.497356e+00 1.528772e+00 1.596058e+00 1.853267e+00 1.858026e+00
#> [3446] 1.862799e+00 1.867585e+00 4.606114e+01 4.219440e+01 3.260313e+01
#> [3451] 1.886859e+00 3.260021e+01 1.896576e+00 4.585904e+00 4.964711e+01
#> [3456] 1.931895e+00 1.936835e+00 1.941788e+00 1.946755e+00 1.951735e+00
#> [3461] 1.956729e+00 1.961735e+00 1.966756e+00 1.971789e+00 4.892278e+00
#> [3466] 4.429977e+00 2.007584e+00 2.012693e+00 2.017815e+00 2.022951e+00
#> [3471] 2.028100e+00 2.033263e+00 2.038439e+00 2.043629e+00 2.048832e+00
#> [3476] 2.054049e+00 2.059279e+00 2.064523e+00 2.090976e+00 2.096268e+00
#> [3481] 2.101574e+00 2.106894e+00 2.112227e+00 2.117574e+00 2.122935e+00
#> [3486] 2.128309e+00 2.133697e+00 2.139099e+00 2.144514e+00 2.149943e+00
#> [3491] 3.330120e+01 3.329760e+01 3.329378e+01 3.328972e+01 3.328544e+01
#> [3496] 1.982369e+00 1.987301e+00 1.992247e+00 3.326604e+01 4.869368e+01
#> [3501] 5.516492e+00 3.339188e+01 3.338499e+01 3.337788e+01 2.050788e+00
#> [3506] 3.336297e+01 2.060951e+00 2.066052e+00 2.071167e+00 3.394498e+01
#> [3511] 2.127120e+00 2.132423e+00 2.137740e+00 5.993786e+01 7.384441e+00
#> [3516] 7.388479e+00 7.392520e+00 7.396564e+00 7.400611e+00 5.913966e+01
#> [3521] 7.408714e+00 8.794261e+01 8.526022e+01 6.960733e+01 6.458086e+01
#> [3526] 7.759055e+01 5.932225e+01 5.918475e+01 7.497575e+01 7.731815e+00
#> [3531] 8.102867e+00 8.127091e+00 6.103881e+01 8.257439e+00 6.177471e+01
#> [3536] 9.091105e+00 9.675555e+00 6.852577e+01 9.807426e+00 6.839508e+01
#> [3541] 1.213602e+01 1.083787e+01 2.981119e+01 9.577387e+00 8.340642e+01
#> [3546] 7.660984e+00 6.088886e+01 2.378460e+01 7.982649e+00 7.916682e+00
#> [3551] 7.809607e+00 7.774715e+00 7.777798e+00 7.772967e+00 7.774982e+00
#> [3556] 8.115400e+00 8.224847e+00 2.026751e+00 1.535867e+00 1.465530e+00
#> [3561] 1.405863e+00 1.401180e+00 1.393308e+00 1.404691e+00 1.348133e+00
#> [3566] 1.347751e+00 1.245632e+00 1.250791e+00 7.134465e-01 5.635551e-01
#> [3571] 4.711775e-01 4.804371e-01 6.135677e+00 2.785144e+00 2.147214e+01
#> [3576] 2.787372e+00 2.135769e+01 2.789599e+00 2.790712e+00 2.791824e+00
#> [3581] 9.572089e+00 4.631863e+00 2.101625e+01 2.924869e+00 2.925883e+00
#> [3586] 2.926897e+00 2.927910e+00 2.928921e+00 2.929932e+00 2.930941e+00
#> [3591] 2.931949e+00 2.932956e+00 2.933961e+00 2.934966e+00 2.935969e+00
#> [3596] 3.067074e+00 3.067969e+00 3.068862e+00 3.069753e+00 3.070642e+00
#> [3601] 3.071528e+00 3.072413e+00 3.073296e+00 3.074176e+00 3.075055e+00
#> [3606] 3.075931e+00 3.076805e+00 2.784029e+00 2.785144e+00 2.147214e+01
#> [3611] 2.787372e+00 2.135769e+01 2.789599e+00 3.609542e+00 2.791824e+00
#> [3616] 5.334746e+00 2.794048e+00 2.101625e+01 2.924869e+00 2.925883e+00
#> [3621] 2.926897e+00 2.927910e+00 2.928921e+00 2.929932e+00 2.930941e+00
#> [3626] 2.931949e+00 2.102181e+01 2.933961e+00 2.934966e+00 2.935969e+00
#> [3631] 3.067074e+00 3.067969e+00 3.068862e+00 3.069753e+00 3.070642e+00
#> [3636] 3.071528e+00 3.072413e+00 3.073296e+00 3.074176e+00 3.075055e+00
#> [3641] 3.075931e+00 3.076805e+00 2.229411e+01 1.416162e+01 1.414172e+01
#> [3646] 1.412178e+01 1.410181e+01 1.408180e+01 1.406174e+01 1.404166e+01
#> [3651] 1.402153e+01 1.400137e+01 1.398117e+01 3.182166e+00 3.187586e+00
#> [3656] 3.193019e+00 3.198465e+00 3.203923e+00 3.209394e+00 3.214877e+00
#> [3661] 3.220374e+00 3.225883e+00 1.022173e+01 3.236939e+00 7.726790e+00
#> [3666] 6.056336e+00 5.596318e+00 6.072314e+00 3.362155e+00 3.367772e+00
#> [3671] 3.373401e+00 5.077223e+00 4.382414e+00 5.091906e+00 8.546759e+00
#> [3676] 3.401732e+00 3.442360e+00 3.448076e+00 3.453805e+00 3.459546e+00
#> [3681] 3.465300e+00 3.471065e+00 3.476843e+00 3.482633e+00 3.488435e+00
#> [3686] 3.494249e+00 3.500075e+00 3.505913e+00 3.688846e+00 3.694702e+00
#> [3691] 3.700570e+00 3.706449e+00 3.712340e+00 3.718242e+00 3.724156e+00
#> [3696] 3.730081e+00 3.736018e+00 3.741966e+00 3.747926e+00 3.753896e+00
#> [3701] 3.848141e+00 3.853556e+00 3.858983e+00 3.864421e+00 3.869871e+00
#> [3706] 3.875332e+00 3.880805e+00 3.886290e+00 7.521456e+00 1.571786e+01
#> [3711] 5.058696e+00 4.021426e+00 4.026952e+00 4.032490e+00 4.038039e+00
#> [3716] 4.043599e+00 4.049171e+00 4.054753e+00 4.060347e+00 4.065952e+00
#> [3721] 4.326696e+01 4.077194e+00 4.082832e+00 4.215606e+00 4.221241e+00
#> [3726] 4.226887e+00 4.232543e+00 4.238209e+00 4.243886e+00 4.249574e+00
#> [3731] 4.255272e+00 4.260980e+00 4.266699e+00 4.272429e+00 4.278168e+00
#> [3736] 5.407766e+00 1.572708e+01 1.045164e+01 7.030098e+00 5.427829e+00
#> [3741] 1.399055e+01 1.399324e+01 9.824656e+00 5.448023e+00 1.366034e+01
#> [3746] 9.090303e+00
# }

# A generalized Pareto EV state (evinf 1.1.0, experimental; see
# ?evinf_family) with the scale depending on x1, tested against the
# Pareto model.
# \donttest{
data(sim_evzinb)
m_gpd <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE,
            family = evinf_family(ev = "gpd"), formula_scale = ~ x1,
            control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(m_gpd, component = "scale")
#> (Intercept)          x1 
#>   0.2841389  -0.1339291 
lr_test(m_gpd, restrict = "pure_pareto")
#> # A tibble: 1 × 7
#>   vars        loglik_full loglik_restricted    df statistic  prob gpd_refit
#>   <chr>             <dbl>             <dbl> <int>     <dbl> <dbl> <lgl>    
#> 1 pure_pareto      -2431.            -2431.     2     0.110 0.946 FALSE    
# }
```
