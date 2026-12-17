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
model <- evzinb(y~x1+x2+x3,data=sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.

# sim_evzinb was drawn with the exposure as an offset in the count state
# (see ?sim_evzinb); this is the model it was drawn from.
model_exp <- evzinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
                    data = sim_evzinb, bootstrap = FALSE)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(model_exp)
#>  count_(Intercept)           count_x1           count_x2           count_x3 
#>          1.0166494          0.5045439         -0.3357213          0.1770077 
#>   zero_(Intercept)            zero_x1            zero_x2            zero_x3 
#>         -1.1884755          0.1013949          0.5498345         -0.1723457 
#>    evi_(Intercept)             evi_x1             evi_x2             evi_x3 
#>         -3.1279647          0.7280104          0.2937412          0.5046237 
#> pareto_(Intercept)          pareto_x1          pareto_x2          pareto_x3 
#>          1.0136432         -0.2519315          0.4114309         -0.2369054 
#>           alpha_nb               c_ev 
#>          0.5690663         50.0000000 
# }

# Peacekeeping and one-sided violence, with an in-formula log1p() transform
# for the Pareto (extreme-value) component (see `?hks`).
# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") over the default range
# takes about 30 s on hks without a parallel plan, so this example
# searches a narrow range around the profile maximum (C_EV = 195) with the
# cheaper ascent. Set future::plan(future::multisession) and drop `control` for
# the default search.
hks_mod <- evzinb(
  osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp,
  formula_pareto = ~ log1p(troopLag),
  data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
  control = evinf_control(c_search = "ascent", c.lim = c(180, 215))
)
summary(hks_mod)
#> EVZINB model summary
#> ====================
#> 
#> Count component (negative binomial)
#>                       Estimate Std. Error approx t Pr(boot)
#> (Intercept)           3.095279   2.115106    1.463     <0.5
#> troopLag             -0.138640   0.010915  -12.701     <0.5
#> policeLag            -2.859815   0.379117   -7.543     <0.5
#> militaryobserversLag  5.773055   0.300102   19.237     <0.5
#> epduration           -0.002302   0.001382   -1.665     <0.5
#> lntpop               -0.152777   0.193433   -0.790        1
#> brv_AllLag_log        0.014572   0.028758    0.507     <0.5
#> osvAllLagDum          0.461779   0.197137    2.342     <0.5
#> incomp                0.854288   0.087238    9.793     <0.5
#> 
#> Zero-inflation component
#>                        Estimate Std. Error approx t Pr(boot)
#> (Intercept)           9.208e+00  1.410e+00    6.532     <0.5
#> troopLag              1.692e-01  4.282e-02    3.950     <0.5
#> policeLag            -1.006e-01  1.546e+00   -0.065        1
#> militaryobserversLag -3.896e+00  7.913e-01   -4.924     <0.5
#> epduration           -5.760e-03  4.065e-05 -141.723     <0.5
#> lntpop               -5.203e-01  9.131e-02   -5.698     <0.5
#> brv_AllLag_log       -3.721e-01  9.187e-04 -404.969     <0.5
#> osvAllLagDum         -3.220e+00  1.854e-01  -17.371     <0.5
#> incomp               -9.173e-01  3.319e-01   -2.764     <0.5
#> 
#> Extreme-value inflation component
#>                        Estimate Std. Error approx t Pr(boot)
#> (Intercept)          -21.968554   1.220264  -18.003     <0.5
#> troopLag               0.185993   0.069842    2.663     <0.5
#> policeLag             -4.152476   1.552212   -2.675     <0.5
#> militaryobserversLag  -6.159548   1.296132   -4.752     <0.5
#> epduration            -0.005912   0.001828   -3.235     <0.5
#> lntpop                 1.297878   0.004791  270.914     <0.5
#> brv_AllLag_log         0.060689   0.050282    1.207     <0.5
#> osvAllLagDum          -0.117622   0.317137   -0.371     <0.5
#> incomp                 3.660532   0.322498   11.351     <0.5
#> 
#> Pareto (extreme value) component
#>                 Estimate Std. Error approx t Pr(boot)
#> (Intercept)      0.01823    0.12406    0.147        1
#> log1p(troopLag) -0.94915    0.08519  -11.141     <0.5
#> 
#> ----------------------------------------
#> alpha_NB: 2.537   C_EV: 195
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
#>    [1] 1.369701e+02 1.786208e+02 1.961321e+02 1.669406e+02 1.886612e+02
#>    [6] 3.534341e+01 3.532079e+01 3.529808e+01 3.527527e+01 3.525237e+01
#>   [11] 3.522938e+01 3.687742e+01 3.685234e+01 3.682716e+01 3.680188e+01
#>   [16] 3.677650e+01 3.675101e+01 3.672543e+01 3.669974e+01 3.667395e+01
#>   [21] 3.664805e+01 3.662205e+01 3.659595e+01 3.478302e+01 3.475885e+01
#>   [26] 3.473458e+01 3.471020e+01 3.468573e+01 3.466117e+01 3.463650e+01
#>   [31] 3.461173e+01 3.458687e+01 1.242984e+02 3.453684e+01 3.451167e+01
#>   [36] 1.329411e+01 2.354606e+01 2.461663e+01 1.324852e+01 2.423914e+01
#>   [41] 1.073137e+00 1.074987e+00 1.076842e+00 1.078701e+00 1.080563e+00
#>   [46] 1.082430e+00 1.114668e+00 1.116545e+00 1.118426e+00 1.120311e+00
#>   [51] 1.122200e+00 1.124093e+00 1.125990e+00 1.127891e+00 1.129796e+00
#>   [56] 1.131705e+00 1.133618e+00 1.135535e+00 1.104513e+00 1.106437e+00
#>   [61] 1.108365e+00 1.110296e+00 1.112232e+00 1.114172e+00 1.116116e+00
#>   [66] 1.118063e+00 1.120015e+00 1.277387e+01 1.123930e+00 1.125894e+00
#>   [71] 1.239462e+02 1.235864e+02 1.232268e+02 1.228675e+02 1.225085e+02
#>   [76] 1.221498e+02 1.217914e+02 1.214332e+02 1.210754e+02 1.207178e+02
#>   [81] 1.203606e+02 1.701981e+02 1.794888e+02 1.737862e+02 1.586273e+02
#>   [86] 1.486443e+02 1.589854e+02 1.202443e+02 1.198830e+02 1.195222e+02
#>   [91] 3.003624e+01 1.188015e+02 2.999959e+01 1.201564e+02 1.197915e+02
#>   [96] 1.194271e+02 1.190630e+02 1.186993e+02 1.183360e+02 1.179731e+02
#>  [101] 1.176106e+02 1.604717e+02 1.547559e+02 1.165255e+02 1.627512e+02
#>  [106] 1.561091e+02 1.537761e+02 1.172381e+02 1.595251e+02 1.437621e+02
#>  [111] 1.363272e+02 1.379059e+02 1.484730e+02 1.509351e+02 1.256925e+02
#>  [116] 1.259705e+02 1.274600e+02 1.354685e+02 1.157916e+02 1.287104e+02
#>  [121] 1.238832e+02 6.830371e+01 1.335133e+02 1.524407e+02 1.562154e+02
#>  [126] 1.713900e+02 1.432207e+02 1.471904e+02 6.416011e+01 1.382514e+02
#>  [131] 1.207248e+02 4.696655e+01 1.488575e+02 5.191031e+01 2.049020e+02
#>  [136] 2.119619e+02 2.324727e+02 7.891211e+01 7.896484e+01 1.009832e+02
#>  [141] 2.830138e+02 2.765210e+02 2.615533e+02 2.568486e+02 2.637777e+02
#>  [146] 2.622509e+02 2.642862e+02 2.390307e+02 7.373946e+01 2.301807e+02
#>  [151] 2.305441e+02 2.093313e+02 2.131592e+02 2.601476e+02 2.642790e+02
#>  [156] 2.504871e+02 2.954212e+02 3.066546e+02 3.195390e+02 2.658944e+02
#>  [161] 2.700543e+02 2.336887e+02 6.719507e+01 1.940334e+02 6.083750e+01
#>  [166] 1.768205e+01 1.402325e+01 1.449696e+01 1.695941e+01 1.654370e+01
#>  [171] 1.329006e+01 1.359049e+01 1.371851e+01 1.442417e+01 1.514539e+01
#>  [176] 1.814883e+01 1.711076e+01 1.354624e+01 1.477095e+01 1.542464e+01
#>  [181] 1.576387e+01 1.545581e+01 1.543499e+01 1.703133e+01 2.442244e+01
#>  [186] 2.169337e+01 2.346415e+01 2.069824e+01 2.393907e+00 2.399090e+00
#>  [191] 2.404286e+00 2.409496e+00 2.414718e+00 2.419955e+00 2.425204e+00
#>  [196] 2.430467e+00 2.435744e+00 2.441034e+00 1.059497e+01 2.504028e+00
#>  [201] 2.509385e+00 2.514756e+00 2.520139e+00 1.070331e+01 2.530947e+00
#>  [206] 2.536371e+00 2.541809e+00 2.547260e+00 2.552724e+00 2.558202e+00
#>  [211] 2.563693e+00 2.563784e+00 2.569299e+00 2.574828e+00 2.580370e+00
#>  [216] 2.585926e+00 2.591495e+00 2.597078e+00 2.602674e+00 2.608283e+00
#>  [221] 2.613906e+00 2.619542e+00 2.625192e+00 2.664871e+00 2.670564e+00
#>  [226] 2.676269e+00 2.681988e+00 2.687720e+00 2.693466e+00 2.699225e+00
#>  [231] 2.704997e+00 2.710783e+00 6.600464e+00 2.722394e+00 7.439471e+00
#>  [236] 2.768731e+00 3.580002e+00 5.308356e+00 4.775003e+01 4.069957e+01
#>  [241] 7.737634e+00 4.188146e+01 4.278629e+01 3.520896e+01 4.041821e+01
#>  [246] 4.804780e+01 4.596474e+01 4.903745e+01 3.518586e+01 4.974722e+01
#>  [251] 4.783144e+01 4.533759e+01 4.851304e+01 4.889627e+01 4.985983e+01
#>  [256] 3.494592e+01 4.990545e+01 4.698803e+01 4.837651e+00 4.476532e+01
#>  [261] 4.593641e+01 2.995324e+00 4.956504e+01 4.978107e+01 5.134262e+01
#>  [266] 4.453532e+01 3.467621e+01 4.759298e+01 4.896006e+01 4.545623e+01
#>  [271] 5.101426e+01 4.496989e+01 5.197308e+01 4.032268e+01 5.939803e+00
#>  [276] 4.932993e+01 8.037808e+00 1.244015e+01 4.607724e+01 4.606745e+01
#>  [281] 1.189701e+01 3.437456e+01 4.047603e+01 4.488877e+01 3.436069e+01
#>  [286] 3.272398e+00 7.229402e+00 7.463354e+00 4.072806e+01 3.414572e+01
#>  [291] 4.241333e+01 4.612817e+01 4.781799e+01 4.471556e+01 4.626143e+01
#>  [296] 1.063218e+01 4.723404e+01 4.613837e+01 4.481631e+01 4.890902e+01
#>  [301] 4.569605e+01 4.514104e+01 4.540092e+01 4.639200e+01 4.747934e+01
#>  [306] 4.305373e+01 1.272048e+01 4.517007e+01 1.330318e+01 1.218849e+01
#>  [311] 1.300807e+01 1.340950e+01 4.434449e+01 4.217321e+01 4.454384e+01
#>  [316] 4.419038e+01 4.408145e+01 4.373074e+01 4.501926e+01 4.375123e+01
#>  [321] 4.208927e+01 4.353455e+01 4.232241e+01 1.428197e+01 4.177112e+01
#>  [326] 1.066904e+01 4.527106e+01 4.359999e+01 4.085652e+01 4.031220e+01
#>  [331] 1.336504e+01 4.087147e+01 4.198992e+01 4.106879e+01 4.353026e+01
#>  [336] 4.167944e+01 3.244969e+01 4.114817e+01 4.099540e+01 9.176551e+00
#>  [341] 3.868271e+01 3.876350e+01 4.104290e+01 4.111810e+01 4.148440e+01
#>  [346] 3.879905e+01 1.098521e+01 1.373059e+01 3.934335e+01 4.440008e+00
#>  [351] 8.509601e+00 5.899301e+01 2.170646e+01 1.161566e+01 1.291734e+01
#>  [356] 8.647578e+00 1.288028e+01 4.779214e+00 3.886383e+01 1.050733e+01
#>  [361] 4.805737e+01 4.517674e+01 4.408611e+01 1.183982e+01 4.127744e+01
#>  [366] 4.782787e+01 4.862599e+01 4.799298e+01 1.637082e+01 1.323954e+01
#>  [371] 1.054946e+01 1.114448e+01 1.309586e+01 6.727467e+00 1.439095e+01
#>  [376] 6.710031e+00 5.293620e+00 5.116005e+00 5.390165e+00 4.384295e+00
#>  [381] 4.245681e+00 4.252642e+00 4.340520e+00 4.375248e+00 4.382466e+00
#>  [386] 4.389684e+00 4.396902e+00 4.447043e+00 4.454372e+00 4.519421e+00
#>  [391] 4.526880e+00 2.456389e+00 2.461604e+00 2.466832e+00 2.472074e+00
#>  [396] 2.477329e+00 2.482597e+00 2.487879e+00 2.493174e+00 2.498483e+00
#>  [401] 4.546641e+01 2.509140e+00 2.559692e+00 6.184715e+01 3.635157e+01
#>  [406] 2.575882e+00 2.581305e+00 2.586742e+00 8.903152e+00 6.753122e+00
#>  [411] 5.136891e+01 2.608623e+00 2.614127e+00 2.619644e+00 2.669312e+00
#>  [416] 3.630131e+01 2.680451e+00 3.624636e+01 3.621860e+01 3.489026e+00
#>  [421] 2.702888e+00 2.708531e+00 2.714187e+00 2.719857e+00 2.725539e+00
#>  [426] 2.731235e+00 2.774713e+00 6.780641e+00 2.786200e+00 2.791964e+00
#>  [431] 2.797741e+00 2.803531e+00 2.809334e+00 2.815151e+00 3.948807e+01
#>  [436] 2.826823e+00 2.832679e+00 2.838548e+00 2.884202e+00 2.890111e+00
#>  [441] 2.896033e+00 2.901968e+00 3.582570e+01 3.579128e+01 2.919852e+00
#>  [446] 2.925839e+00 3.568702e+01 3.565194e+01 2.943878e+00 2.949917e+00
#>  [451] 3.015725e+00 3.021807e+00 3.027901e+00 3.034009e+00 3.040129e+00
#>  [456] 3.046261e+00 3.052406e+00 3.058564e+00 3.064735e+00 3.070918e+00
#>  [461] 3.077114e+00 3.083322e+00 3.152267e+00 3.158514e+00 3.164773e+00
#>  [466] 3.543467e+01 3.177329e+00 3.183625e+00 3.531122e+01 3.196255e+00
#>  [471] 3.202587e+00 3.208932e+00 4.844547e+01 3.221658e+00 4.025865e+01
#>  [476] 3.428127e+00 3.561752e+01 4.768720e+01 3.447441e+00 3.453901e+00
#>  [481] 3.460373e+00 3.466856e+00 3.473350e+00 3.479855e+00 3.486371e+00
#>  [486] 3.492898e+00 3.564485e+00 3.571035e+00 3.577595e+00 1.089822e+01
#>  [491] 3.590747e+00 3.597338e+00 3.603941e+00 3.610553e+00 3.617176e+00
#>  [496] 3.623809e+00 3.630453e+00 1.246945e+01 9.850675e+00 7.545596e+00
#>  [501] 8.107463e+00 3.731015e+00 6.502148e+00 3.744421e+00 3.751138e+00
#>  [506] 9.039060e+00 3.764601e+00 3.771347e+00 5.530355e+00 3.784866e+00
#>  [511] 1.196701e+01 4.035162e+00 4.041905e+00 1.001749e+01 4.055416e+00
#>  [516] 4.062184e+00 4.068959e+00 1.022258e+01 4.082532e+00 4.089329e+00
#>  [521] 4.096135e+00 4.102947e+00 4.365319e+00 4.372052e+00 4.378792e+00
#>  [526] 4.385537e+00 4.392288e+00 7.968091e+00 4.405807e+00 4.412574e+00
#>  [531] 4.419347e+00 4.426125e+00 2.249617e+01 4.439697e+00 4.568131e+00
#>  [536] 4.574868e+00 4.581609e+00 4.588353e+00 4.595102e+00 4.601855e+00
#>  [541] 4.608611e+00 4.615371e+00 4.622134e+00 4.628901e+00 4.635671e+00
#>  [546] 4.642444e+00 4.770218e+00 4.776922e+00 3.373814e+01 3.367239e+01
#>  [551] 3.360668e+01 3.354099e+01 3.347533e+01 4.817188e+00 4.823905e+00
#>  [556] 4.830623e+00 4.837343e+00 4.844063e+00 4.968685e+00 4.975321e+00
#>  [561] 4.981956e+00 4.988591e+00 4.995226e+00 5.001861e+00 5.008495e+00
#>  [566] 5.015128e+00 5.021761e+00 3.270698e+01 5.035024e+00 5.041653e+00
#>  [571] 3.270858e+01 5.167162e+00 3.257247e+01 4.254728e+01 4.234364e+01
#>  [576] 3.236874e+01 3.828382e+01 5.206291e+00 5.212803e+00 4.142757e+01
#>  [581] 4.030307e+01 3.817506e+01 4.094464e+01 8.798494e+00 1.438799e+01
#>  [586] 3.187071e+01 5.372722e+00 5.379090e+00 5.385452e+00 5.391808e+00
#>  [591] 5.482637e+00 5.489175e+00 5.495706e+00 1.298395e+01 2.986615e+00
#>  [596] 2.992004e+00 2.997406e+00 3.002821e+00 3.008249e+00 3.013690e+00
#>  [601] 3.019144e+00 3.024611e+00 7.700621e+00 5.875798e+00 3.041089e+00
#>  [606] 1.338535e+01 1.400005e+01 2.101947e+01 3.062897e+00 3.068467e+00
#>  [611] 3.074050e+00 3.079646e+00 3.085255e+00 3.090877e+00 3.096511e+00
#>  [616] 3.102159e+00 3.107819e+00 3.321613e+00 3.327322e+00 3.333044e+00
#>  [621] 3.338778e+00 3.344524e+00 3.350283e+00 3.356054e+00 3.361837e+00
#>  [626] 3.367633e+00 3.373442e+00 3.379262e+00 3.385095e+00 3.605284e+00
#>  [631] 3.611142e+00 3.617011e+00 3.622893e+00 3.628786e+00 3.634691e+00
#>  [636] 3.640607e+00 3.646535e+00 3.652475e+00 3.658427e+00 3.664390e+00
#>  [641] 3.670365e+00 2.548700e+01 1.288116e+01 5.978889e+01 1.288130e+01
#>  [646] 2.757803e+01 1.288140e+01 1.288142e+01 1.288143e+01 7.835237e+01
#>  [651] 7.813747e+01 7.792279e+01 1.341873e+01 1.107866e+02 7.896996e+01
#>  [656] 7.874955e+01 7.852939e+01 7.830950e+01 1.069727e+02 1.035299e+02
#>  [661] 1.341404e+01 1.341337e+01 7.721401e+01 1.341199e+01 7.842852e+01
#>  [666] 7.820420e+01 8.342173e+01 7.775644e+01 7.753301e+01 7.730989e+01
#>  [671] 7.708706e+01 7.686455e+01 3.685221e+01 1.394868e+01 1.394724e+01
#>  [676] 7.597762e+01 2.792340e+01 7.712642e+01 8.205255e+01 1.449812e+01
#>  [681] 7.644721e+01 1.449382e+01 1.449163e+01 7.577109e+01 1.448717e+01
#>  [686] 1.448491e+01 7.509815e+01 1.448030e+01 1.298399e+01 9.621843e+01
#>  [691] 7.008322e+01 6.987846e+01 6.967403e+01 1.297978e+01 6.926617e+01
#>  [696] 6.906275e+01 9.143827e+01 6.865693e+01 1.297503e+01 6.825248e+01
#>  [701] 3.049819e+01 7.573885e+01 9.384067e+01 6.846228e+01 8.630122e+01
#>  [706] 8.777150e+01 6.784919e+01 2.412160e+01 6.744231e+01 3.524189e+01
#>  [711] 8.250296e+01 8.053977e+01 4.371447e+01 9.878598e+01 8.923872e+01
#>  [716] 9.857090e+01 1.983638e+01 7.029165e+01 1.981447e+01 4.696994e+01
#>  [721] 9.455264e+01 5.067229e+01 3.988415e+01 2.754695e+01 9.029010e+01
#>  [726] 9.700826e+01 5.086992e+01 1.394068e+01 8.572390e+01 9.124612e+01
#>  [731] 9.279699e+01 6.493909e+01 8.247342e+01 6.772167e+01 5.295684e+01
#>  [736] 5.349043e+01 4.861586e+01 8.889807e+01 8.183748e+01 5.392608e+01
#>  [741] 5.937664e+01 5.411437e+01 7.994549e+01 5.744953e+01 2.504295e+01
#>  [746] 2.035012e+01 6.229675e+01 1.424739e+01 3.555432e+01 6.256767e+01
#>  [751] 6.236683e+01 6.750179e+01 5.748062e+01 8.552142e+01 6.882968e+01
#>  [756] 5.890297e+01 1.459023e+01 5.584688e+01 2.067939e+01 6.191931e+01
#>  [761] 7.587273e+01 8.968192e+01 4.279546e+01 1.591390e+01 8.491425e+01
#>  [766] 8.835229e+01 6.346766e+01 7.834540e+01 7.983586e+01 5.687956e+01
#>  [771] 6.293645e+01 7.955002e+01 5.963892e+01 8.478922e+01 6.638891e+01
#>  [776] 8.333667e+01 6.107958e+01 6.087395e+01 5.664018e+01 1.632347e+01
#>  [781] 1.631440e+01 6.871418e+01 5.985397e+01 1.628689e+01 6.051377e+01
#>  [786] 7.504990e+01 1.680886e+01 5.989673e+01 8.068440e+01 5.948819e+01
#>  [791] 5.928477e+01 7.328225e+01 7.808728e+01 5.867791e+01 7.348863e+01
#>  [796] 7.150280e+01 8.459652e+01 8.485207e+01 8.325510e+01 8.078311e+01
#>  [801] 5.862928e+01 5.842568e+01 7.173518e+01 7.121628e+01 6.207583e+01
#>  [806] 6.893322e+01 6.346734e+01 7.135833e+01 6.326421e+01 5.779224e+01
#>  [811] 1.782272e+01 5.644703e+01 6.304149e+01 5.781150e+01 3.274644e+01
#>  [816] 6.021573e+01 6.294060e+01 7.704426e+01 5.853824e+01 7.220324e+01
#>  [821] 9.645905e+01 1.270696e+02 9.361939e+01 7.187894e+01 6.395357e+01
#>  [826] 5.500657e+01 5.688026e+01 6.278696e+01 5.958226e+01 6.627880e+01
#>  [831] 6.019471e+01 3.769465e+01 3.532556e+01 3.187513e+01 3.344359e+01
#>  [836] 3.535633e+01 4.029302e+01 3.716594e+01 3.241209e+01 3.771905e+01
#>  [841] 2.335381e+01 3.730222e+01 2.870791e+01 6.643024e+00 1.533231e+01
#>  [846] 5.920412e+01 9.405376e+01 5.894323e+01 8.922853e+01 3.708343e+01
#>  [851] 6.829575e+01 9.397153e+00 7.268943e+00 7.273082e+00 7.277223e+00
#>  [856] 7.601251e+00 3.113241e+01 7.609157e+00 7.613113e+00 7.617070e+00
#>  [861] 7.621030e+00 7.624991e+00 7.628953e+00 1.139194e+01 7.636883e+00
#>  [866] 7.640850e+00 7.644818e+00 7.992954e+00 7.996691e+00 8.000428e+00
#>  [871] 8.004165e+00 8.007902e+00 8.011638e+00 8.015374e+00 8.019109e+00
#>  [876] 8.022844e+00 8.026578e+00 8.030311e+00 8.034043e+00 8.383657e+00
#>  [881] 8.387128e+00 2.335340e+01 1.373460e+01 8.397529e+00 8.400990e+00
#>  [886] 8.404449e+00 3.529962e+01 1.079883e+01 8.414808e+00 8.418255e+00
#>  [891] 8.421698e+00 8.524316e+00 2.162695e+01 8.531024e+00 8.534372e+00
#>  [896] 7.694733e+01 6.900720e+01 8.544390e+00 6.364007e+01 3.700065e+01
#>  [901] 8.554368e+00 3.115970e+01 8.560995e+00 8.881621e+00 1.642307e+01
#>  [906] 7.758606e+01 7.249113e+01 3.394446e+01 3.655199e+01 7.061008e+01
#>  [911] 7.628622e+01 7.523754e+01 5.486909e+01 7.093083e+01 4.802990e+01
#>  [916] 3.396222e+01 7.640382e+01 6.076701e+01 6.298988e+01 7.746571e+01
#>  [921] 6.803038e+01 7.036607e+01 3.440062e+01 7.224350e+01 7.375013e+01
#>  [926] 7.336700e+01 6.393094e+01 7.083879e+01 6.574687e+01 6.800373e+01
#>  [931] 7.293629e+01 7.058254e+01 7.420242e+01 6.168540e+01 7.101677e+01
#>  [936] 6.547730e+01 6.981406e+01 2.875550e+01 6.714686e+01 6.880967e+01
#>  [941] 6.438439e+01 6.043906e+01 6.796676e+01 6.517356e+01 6.823815e+01
#>  [946] 9.692172e+00 5.183776e+01 2.502362e+01 6.165765e+01 5.139942e+01
#>  [951] 6.426590e+01 6.999284e+01 6.960301e+01 6.215123e+01 6.316156e+01
#>  [956] 6.428698e+01 6.536393e+01 6.527216e+01 5.958197e+01 5.849390e+01
#>  [961] 6.153129e+01 6.049112e+01 6.028650e+01 3.263943e+01 3.055559e+01
#>  [966] 1.818241e+01 6.486977e+01 5.958673e+01 6.261301e+01 2.729368e+01
#>  [971] 2.407475e+01 6.275186e+01 1.907553e+01 5.838782e+01 5.658040e+01
#>  [976] 1.132045e+01 1.131959e+01 6.229681e+01 6.693169e+01 1.131685e+01
#>  [981] 2.718497e+01 6.525648e+01 6.787889e+01 6.574049e+01 6.368770e+01
#>  [986] 6.305258e+01 6.609510e+01 6.273724e+01 6.349299e+01 6.051842e+01
#>  [991] 6.293422e+01 6.203318e+01 6.305490e+01 6.261829e+01 6.197517e+01
#>  [996] 6.194143e+01 6.044661e+01 6.220866e+01 6.008326e+01 2.723031e+01
#> [1001] 6.446140e+01 6.489259e+01 6.465112e+01 6.265224e+01 6.369542e+01
#> [1006] 6.355430e+01 6.305655e+01 6.220714e+01 3.695641e+01 6.191387e+01
#> [1011] 5.688780e+01 6.072794e+01 6.128453e+01 5.946261e+01 5.956134e+01
#> [1016] 6.054395e+01 5.891830e+01 5.890557e+01 5.702418e+01 5.936175e+01
#> [1021] 5.881681e+01 5.813655e+01 5.438284e+01 5.898791e+01 5.797310e+01
#> [1026] 5.528663e+01 5.638594e+01 5.598840e+01 3.068376e+01 5.625948e+01
#> [1031] 2.418578e+01 5.561441e+01 1.294262e+01 1.588292e+01 1.293066e+01
#> [1036] 1.340409e+01 1.339704e+01 1.338995e+01 5.703845e+01 5.454704e+01
#> [1041] 1.336838e+01 1.336110e+01 1.335377e+01 1.334639e+01 1.333896e+01
#> [1046] 1.628981e+01 1.332397e+01 3.910487e+00 1.738650e+00 5.475967e+00
#> [1051] 2.267547e+00 1.752586e+00 1.757258e+00 1.761942e+00 1.766640e+00
#> [1056] 1.771350e+00 1.776074e+00 1.780810e+00 1.834816e+00 1.839638e+00
#> [1061] 1.844474e+00 1.849323e+00 1.854186e+00 1.859061e+00 1.863950e+00
#> [1066] 1.868852e+00 1.873767e+00 1.878696e+00 1.883638e+00 1.888593e+00
#> [1071] 1.935839e+00 1.940869e+00 1.945913e+00 6.288655e+00 1.956041e+00
#> [1076] 1.961126e+00 1.966223e+00 1.971335e+00 1.976459e+00 1.981598e+00
#> [1081] 1.986749e+00 1.991914e+00 2.036666e+00 2.041901e+00 2.047150e+00
#> [1086] 2.052413e+00 2.057689e+00 2.062979e+00 2.068282e+00 2.073599e+00
#> [1091] 2.078929e+00 2.084274e+00 2.089631e+00 2.095003e+00 2.101000e+00
#> [1096] 2.106399e+00 2.111812e+00 2.117239e+00 2.122679e+00 2.128133e+00
#> [1101] 2.133601e+00 2.139083e+00 2.144578e+00 2.150087e+00 2.155609e+00
#> [1106] 2.161145e+00 1.944892e+00 3.792275e+00 1.954609e+00 1.959488e+00
#> [1111] 1.964379e+00 1.969285e+00 7.735838e+00 4.446245e+00 1.984080e+00
#> [1116] 1.989038e+00 1.994009e+00 2.050429e+00 2.055476e+00 2.060536e+00
#> [1121] 2.065609e+00 2.070696e+00 2.075796e+00 2.080910e+00 2.086037e+00
#> [1126] 2.091177e+00 2.096331e+00 2.101499e+00 2.106680e+00 2.162010e+00
#> [1131] 2.167262e+00 2.172527e+00 2.177806e+00 2.183099e+00 2.188405e+00
#> [1136] 2.193725e+00 2.199058e+00 2.204405e+00 2.209766e+00 2.215140e+00
#> [1141] 2.220528e+00 7.954821e+01 3.945271e+01 4.348438e+01 2.773002e+01
#> [1146] 1.403250e+01 1.143672e+02 2.604630e+01 2.420476e+01 5.422249e+01
#> [1151] 6.870740e+01 7.408417e+01 2.964825e+01 7.157637e+01 1.914371e+01
#> [1156] 6.714330e+01 7.032643e+01 9.763054e+00 1.314249e+01 6.560217e+00
#> [1161] 4.928734e+01 5.316049e+01 2.527265e+01 3.049115e+01 6.615919e+01
#> [1166] 2.269694e+01 1.108309e+01 2.622629e+01 5.892439e+01 9.097230e+00
#> [1171] 1.924900e+01 1.252624e+02 1.709615e+02 4.370749e+01 2.729029e+01
#> [1176] 2.098761e+01 2.057743e+01 1.611184e+01 1.523366e+01 6.709800e+00
#> [1181] 1.085091e+01 7.197543e+01 7.375352e+00 7.500938e+00 6.380295e+00
#> [1186] 6.177220e+00 6.081841e+00 6.250634e+00 1.007311e+01 5.966895e+00
#> [1191] 6.225685e+00 6.581954e+00 6.137992e+00 7.305328e+00 8.652922e+00
#> [1196] 6.876882e+00 9.491045e+00 7.998539e+00 6.915872e+00 6.800878e+00
#> [1201] 6.211587e+00 5.510121e+00 5.824061e+00 4.815918e+00 4.786997e+00
#> [1206] 3.924355e+00 3.031800e+00 4.519917e+00 6.450646e+00 2.790041e+00
#> [1211] 5.297645e+00 2.277037e+00 1.815704e+01 2.108240e+01 2.274808e+01
#> [1216] 2.266935e+01 2.463279e+01 3.220598e+01 3.986540e+01 1.866307e+01
#> [1221] 5.918277e+01 5.584732e+01 5.361993e+01 5.553285e+01 5.724932e+01
#> [1226] 4.978975e+01 4.625727e+01 2.292154e+01 1.651144e+01 4.325289e+01
#> [1231] 4.777717e+01 5.275885e+01 5.188206e+01 4.013249e+01 4.004514e+01
#> [1236] 4.794049e+01 4.884667e+01 5.066808e+01 4.835704e+01 3.973006e+01
#> [1241] 5.191616e+01 3.956127e+01 5.034536e+01 5.134133e+01 4.819944e+01
#> [1246] 1.187774e+01 4.986730e+01 5.032209e+01 5.092706e+01 4.340653e+01
#> [1251] 4.977928e+01 5.146576e+01 4.846825e+01 4.090701e+01 5.561611e+01
#> [1256] 5.400333e+01 4.575904e+01 4.050691e+01 6.868461e+00 6.873239e+00
#> [1261] 6.878010e+00 6.882774e+00 6.887531e+00 6.892281e+00 6.897023e+00
#> [1266] 7.115632e+00 7.120121e+00 7.124600e+00 3.989756e+01 3.979683e+01
#> [1271] 3.969627e+01 3.959588e+01 3.949568e+01 3.939565e+01 7.155696e+00
#> [1276] 3.919612e+01 7.164493e+00 3.946042e+01 7.389008e+00 7.393103e+00
#> [1281] 7.397186e+00 7.401257e+00 7.405316e+00 7.409362e+00 7.413396e+00
#> [1286] 7.417418e+00 7.421426e+00 7.425421e+00 7.429403e+00 1.091140e+00
#> [1291] 1.092971e+00 1.094807e+00 1.096647e+00 1.098492e+00 1.100340e+00
#> [1296] 1.102192e+00 1.104049e+00 1.105909e+00 1.107774e+00 1.109642e+00
#> [1301] 1.142326e+00 1.144204e+00 1.146085e+00 1.147971e+00 1.149860e+00
#> [1306] 1.151754e+00 1.153651e+00 1.155553e+00 1.157458e+00 1.159367e+00
#> [1311] 1.161280e+00 1.163198e+00 1.197951e+00 3.338508e+00 1.201802e+00
#> [1316] 1.203734e+00 1.205669e+00 1.207608e+00 1.209551e+00 1.811568e+00
#> [1321] 4.648485e+00 3.093353e+00 1.217361e+00 1.219323e+00 3.675802e+00
#> [1326] 1.253070e+00 1.255040e+00 1.257014e+00 1.258991e+00 1.260972e+00
#> [1331] 1.262957e+00 1.264945e+00 1.266936e+00 1.268931e+00 1.270930e+00
#> [1336] 1.272933e+00 1.265855e+00 1.267866e+00 1.269880e+00 1.271897e+00
#> [1341] 2.095219e+00 1.275943e+00 1.277971e+00 1.280002e+00 1.282037e+00
#> [1346] 1.284076e+00 1.286117e+00 1.288162e+00 1.316565e+00 1.318612e+00
#> [1351] 1.320663e+00 1.322716e+00 1.324773e+00 1.326833e+00 1.328896e+00
#> [1356] 1.330962e+00 1.333032e+00 1.335104e+00 1.337180e+00 1.339259e+00
#> [1361] 1.368312e+00 1.370390e+00 1.372471e+00 1.374555e+00 1.376642e+00
#> [1366] 1.378732e+00 1.380825e+00 1.382920e+00 1.385019e+00 1.387120e+00
#> [1371] 1.389224e+00 1.391331e+00 1.445472e+00 1.447567e+00 1.449664e+00
#> [1376] 1.451764e+00 1.453866e+00 1.455971e+00 4.137703e+00 1.460187e+00
#> [1381] 1.462299e+00 1.464413e+00 1.466530e+00 1.468648e+00 1.505273e+00
#> [1386] 1.507381e+00 1.238931e+01 1.511604e+00 1.513719e+00 1.231841e+01
#> [1391] 1.517954e+00 1.520074e+00 1.224754e+01 1.524320e+00 1.220033e+01
#> [1396] 1.217673e+01 1.225501e+01 1.568633e+00 1.570748e+00 1.572863e+00
#> [1401] 1.574981e+00 1.577099e+00 1.579220e+00 1.581341e+00 1.583464e+00
#> [1406] 1.203704e+01 1.201288e+01 1.589841e+00 1.206127e+01 1.203650e+01
#> [1411] 1.201174e+01 1.198701e+01 1.636951e+00 1.639062e+00 1.191289e+01
#> [1416] 1.188823e+01 1.186358e+01 1.183895e+01 1.181433e+01 1.651741e+00
#> [1421] 1.691225e+00 1.693314e+00 1.695404e+00 1.697495e+00 4.463198e+00
#> [1426] 1.701676e+00 1.703767e+00 1.705858e+00 1.707949e+00 1.710041e+00
#> [1431] 1.712132e+00 2.699197e+00 1.754561e+00 1.161869e+01 1.159322e+01
#> [1436] 1.156777e+01 1.762799e+00 1.151697e+01 1.149161e+01 1.146628e+01
#> [1441] 1.771029e+00 1.773085e+00 1.775140e+00 1.777194e+00 1.817462e+00
#> [1446] 1.401920e+01 1.137040e+01 1.134475e+01 1.376185e+01 1.129354e+01
#> [1451] 1.388678e+01 1.404392e+01 1.121700e+01 1.119156e+01 3.048348e+00
#> [1456] 1.114078e+01 8.953723e+01 7.529031e+01 8.143179e+01 5.308876e+01
#> [1461] 6.831535e+01 5.288138e+01 5.877356e+00 7.633635e+01 5.729359e+01
#> [1466] 5.246636e+01 7.353038e+01 6.785763e+01 6.429586e+01 6.500182e+01
#> [1471] 5.268028e+01 6.097319e+00 5.246560e+01 5.235827e+01 5.225094e+01
#> [1476] 5.214361e+01 1.888092e+01 2.293418e+01 6.131277e+00 6.519950e+00
#> [1481] 6.891715e+00 1.307760e+01 1.187141e+01 1.265351e+01 1.372894e+01
#> [1486] 1.381603e+01 1.499242e+01 1.535848e+01 1.660823e+01 1.857141e+01
#> [1491] 1.566441e+01 1.867679e+01 1.901751e+01 1.124584e+01 8.997372e+00
#> [1496] 8.665624e+00 4.461195e+00 2.735514e+00 1.524546e+00 1.550004e+00
#> [1501] 1.080567e+00 9.644744e+00 6.611062e-01 2.312079e+01 3.462436e+00
#> [1506] 3.467881e+00 1.115819e+01 3.478807e+00 3.484289e+00 3.489783e+00
#> [1511] 3.495289e+00 3.500808e+00 3.506339e+00 3.511882e+00 3.565795e+00
#> [1516] 4.156775e+01 3.576941e+00 3.582532e+00 3.588135e+00 3.593750e+00
#> [1521] 4.860934e+00 4.700579e+00 4.586411e+00 4.591155e+00 4.741100e+00
#> [1526] 4.739966e+00 4.701332e+00 3.871677e+00 3.875701e+00 1.705497e+01
#> [1531] 1.941323e+01 2.185011e+01 2.585405e+01 2.989096e+01 3.437483e+01
#> [1536] 3.474262e+01 3.049447e+01 2.868615e+01 2.535960e+01 1.978787e+01
#> [1541] 2.012883e+01 1.704509e+01 1.733185e+01 1.649963e+01 1.768302e+01
#> [1546] 1.741823e+01 1.423532e+01 1.425547e+01 9.406244e+00 8.137363e+00
#> [1551] 4.013025e+00 4.019004e+00 4.024993e+00 4.030993e+00 4.037004e+00
#> [1556] 4.043025e+00 6.023723e+00 4.055098e+00 4.061150e+00 4.067212e+00
#> [1561] 4.199606e+00 4.205660e+00 4.211723e+00 4.217796e+00 4.223879e+00
#> [1566] 4.229972e+00 4.236074e+00 5.450358e+00 4.248307e+00 4.254438e+00
#> [1571] 4.260578e+00 4.266727e+00 6.549516e+00 4.431596e+00 4.437725e+00
#> [1576] 4.443863e+00 4.450010e+00 4.456165e+00 4.462328e+00 4.468500e+00
#> [1581] 4.474680e+00 4.480869e+00 4.487065e+00 4.493270e+00 4.126787e+00
#> [1586] 4.133125e+00 4.139473e+00 4.145829e+00 4.152195e+00 4.158569e+00
#> [1591] 4.164953e+00 4.171346e+00 4.177747e+00 4.184157e+00 4.190576e+00
#> [1596] 4.197003e+00 8.519062e+00 3.974100e+00 3.979509e+00 3.984929e+00
#> [1601] 9.840402e+00 6.018419e+00 1.259827e+01 7.744268e+00 4.012200e+00
#> [1606] 7.758945e+00 4.023188e+00 3.169845e+00 3.175395e+00 3.180957e+00
#> [1611] 3.186532e+00 6.821999e+00 8.672387e+00 3.203334e+00 3.208960e+00
#> [1616] 3.214599e+00 3.220250e+00 3.225914e+00 3.231591e+00 3.304242e+00
#> [1621] 3.309950e+00 3.315670e+00 3.321403e+00 3.327148e+00 3.332906e+00
#> [1626] 3.338676e+00 3.344458e+00 3.350253e+00 3.356060e+00 3.361880e+00
#> [1631] 3.367712e+00 3.440830e+00 3.446689e+00 3.452561e+00 3.458444e+00
#> [1636] 3.464340e+00 3.470247e+00 3.476167e+00 3.482099e+00 3.488042e+00
#> [1641] 3.493998e+00 3.499966e+00 3.505945e+00 3.380514e+00 3.385945e+00
#> [1646] 3.391389e+00 3.396845e+00 3.402313e+00 3.407794e+00 3.413287e+00
#> [1651] 3.418793e+00 3.424311e+00 1.385183e+01 1.150169e+01 1.773901e+01
#> [1656] 5.694504e+01 7.178814e+00 1.430336e+01 5.762742e+01 5.195921e+01
#> [1661] 5.652881e+01 9.167424e+00 1.191648e+01 1.067261e+01 5.622211e+01
#> [1666] 9.416435e+00 2.985341e+01 2.986719e+01 1.484749e+00 1.489018e+00
#> [1671] 2.990722e+01 2.992012e+01 2.993280e+01 1.506217e+00 1.510548e+00
#> [1676] 1.514891e+00 1.519247e+00 1.541517e+00 1.545927e+00 1.550350e+00
#> [1681] 1.554786e+00 1.559235e+00 1.563696e+00 1.568169e+00 1.572656e+00
#> [1686] 1.577155e+00 3.021357e+01 3.022223e+01 3.023066e+01 1.613480e+00
#> [1691] 3.036893e+01 3.037600e+01 3.038284e+01 1.631928e+00 3.039585e+01
#> [1696] 3.040201e+01 1.645900e+00 1.650583e+00 2.152075e+00 4.702493e+00
#> [1701] 8.459454e+01 1.807766e+02 2.337700e+02 2.493352e+02 2.698141e+01
#> [1706] 2.593922e+01 2.420629e+02 2.386430e+02 2.352714e+02 1.916630e+02
#> [1711] 1.928023e+02 6.013256e+01 3.353490e+00 5.168093e+01 3.343645e+00
#> [1716] 5.095288e+01 3.452376e+00 5.197081e+01 4.685727e+01 3.050067e+00
#> [1721] 3.059744e+00 2.643705e+00 2.769649e+00 3.169428e+00 3.263324e+00
#> [1726] 3.301100e+00 3.782217e+00 3.793202e+00 3.872671e+00 2.319242e+00
#> [1731] 2.065995e+00 2.054481e+00 2.026898e+00 2.032601e+00 3.263951e+01
#> [1736] 2.168250e+00 3.500297e+00 4.964779e+01 3.549301e+00 3.959304e+00
#> [1741] 4.006175e+00 4.053611e+00 4.065239e+00 4.076893e+00 4.088573e+00
#> [1746] 2.122810e+00 1.974883e+00 1.980352e+00 1.985835e+00 1.660366e+00
#> [1751] 1.664889e+00 1.669426e+00 1.673975e+00 1.678537e+00 1.683112e+00
#> [1756] 7.336386e+00 2.551496e+00 1.696913e+00 1.701540e+00 1.706179e+00
#> [1761] 1.711124e+00 1.715790e+00 2.230216e+00 1.725160e+00 5.236071e+00
#> [1766] 6.368259e+00 1.739313e+00 1.744057e+00 1.748814e+00 1.753584e+00
#> [1771] 1.758367e+00 1.763163e+00 4.313718e+00 1.743523e+00 6.326771e+00
#> [1776] 2.636414e+00 3.595265e+00 1.211918e+01 1.064868e+01 9.060206e+00
#> [1781] 1.777366e+00 5.073094e+00 1.787155e+00 1.792069e+00 1.821567e+00
#> [1786] 2.742463e+00 5.889416e+00 4.654280e+00 3.933802e+00 1.846575e+00
#> [1791] 5.140854e+00 4.431413e+00 5.163542e+00 2.413369e+00 1.192086e+00
#> [1796] 1.193770e+00 4.474719e-01 2.724578e-01 2.064636e-01 1.907078e-01
#> [1801] 1.365931e-01 7.455405e-02 2.947206e-02 2.512513e-02 2.454946e-02
#> [1806] 2.475722e-02 2.399470e-02 2.380541e-02 2.474083e-02 2.518346e-02
#> [1811] 2.729050e-02 2.642231e-02 2.871650e-02 2.871936e-02 2.868870e-02
#> [1816] 2.626984e-02 2.638017e-02 2.569288e-02 2.477383e-02 2.586774e-02
#> [1821] 1.798568e+00 1.803266e+00 1.807976e+00 1.812699e+00 1.817435e+00
#> [1826] 1.822185e+00 1.826947e+00 1.831723e+00 1.836512e+00 1.841314e+00
#> [1831] 1.846129e+00 1.883570e+00 1.888448e+00 1.893340e+00 1.898245e+00
#> [1836] 1.903163e+00 1.908095e+00 1.913040e+00 1.917998e+00 1.922969e+00
#> [1841] 1.927954e+00 1.932953e+00 1.937964e+00 1.976686e+00 1.981761e+00
#> [1846] 1.986850e+00 1.991952e+00 1.997068e+00 2.002197e+00 2.007339e+00
#> [1851] 2.012495e+00 2.017665e+00 2.022848e+00 2.028045e+00 2.033255e+00
#> [1856] 1.329411e+01 1.327896e+01 1.326377e+01 1.324852e+01 1.323322e+01
#> [1861] 1.073137e+00 1.074987e+00 1.076842e+00 1.078701e+00 1.080563e+00
#> [1866] 1.082430e+00 1.114668e+00 1.116545e+00 1.118426e+00 1.120311e+00
#> [1871] 1.122200e+00 1.124093e+00 1.125990e+00 1.127891e+00 1.129796e+00
#> [1876] 1.131705e+00 1.133618e+00 1.135535e+00 1.104513e+00 1.106437e+00
#> [1881] 1.108365e+00 1.110296e+00 1.112232e+00 1.114172e+00 1.116116e+00
#> [1886] 1.118063e+00 1.120015e+00 1.277387e+01 1.123930e+00 1.125894e+00
#> [1891] 1.154778e+00 1.156612e+00 1.158449e+00 1.160291e+00 1.162136e+00
#> [1896] 1.163986e+00 1.165839e+00 1.167697e+00 1.169558e+00 1.171424e+00
#> [1901] 1.173293e+00 1.205030e+00 1.206906e+00 1.208786e+00 1.210669e+00
#> [1906] 1.212557e+00 1.214448e+00 1.216344e+00 1.218243e+00 1.220145e+00
#> [1911] 1.222052e+00 1.223963e+00 1.225877e+00 1.218689e+00 1.220611e+00
#> [1916] 1.222538e+00 1.224468e+00 1.226402e+00 1.228339e+00 1.230281e+00
#> [1921] 1.232226e+00 1.234175e+00 1.236127e+00 1.238084e+00 1.240044e+00
#> [1926] 4.027603e-01 4.040074e-01 4.052582e-01 9.051681e+00 1.048063e+01
#> [1931] 1.048494e+01 9.072998e+00 4.115685e-01 4.128418e-01 1.534442e+01
#> [1936] 1.574302e+01 1.580010e+01 4.235887e-01 4.248937e-01 4.262025e-01
#> [1941] 4.275152e-01 4.288318e-01 4.301522e-01 4.314765e-01 4.328047e-01
#> [1946] 4.341368e-01 4.354727e-01 4.368126e-01 4.439515e-01 4.453121e-01
#> [1951] 4.466766e-01 4.480450e-01 4.494175e-01 4.507938e-01 4.521742e-01
#> [1956] 4.535586e-01 4.549470e-01 4.563393e-01 4.577357e-01 4.591361e-01
#> [1961] 4.335110e-01 4.348251e-01 4.361431e-01 4.374649e-01 1.065466e+00
#> [1966] 4.401203e-01 4.414539e-01 8.063584e-01 1.174549e+00 4.454780e-01
#> [1971] 4.468272e-01 7.764594e-01 7.357808e-01 3.776578e-01 3.788473e-01
#> [1976] 1.227732e+00 3.812370e-01 3.824373e-01 1.046180e+00 4.995048e-01
#> [1981] 3.860599e-01 3.872747e-01 3.939579e-01 3.951932e-01 3.964323e-01
#> [1986] 3.976750e-01 3.989215e-01 4.001717e-01 4.014256e-01 4.026833e-01
#> [1991] 8.957168e+00 8.964184e+00 4.064787e-01 4.077514e-01 4.147396e-01
#> [1996] 4.160335e-01 4.173311e-01 4.186326e-01 4.199379e-01 4.212470e-01
#> [2001] 4.225600e-01 4.238769e-01 4.251976e-01 4.265221e-01 4.278506e-01
#> [2006] 4.291829e-01 4.364813e-01 4.378354e-01 4.391934e-01 4.405554e-01
#> [2011] 4.419213e-01 4.432911e-01 4.446649e-01 4.460427e-01 4.474244e-01
#> [2016] 4.488101e-01 4.501998e-01 4.515935e-01 6.584389e+00 2.736208e+00
#> [2021] 2.741546e+00 2.746897e+00 4.610277e+00 2.757640e+00 2.763031e+00
#> [2026] 1.336029e+01 2.773852e+00 2.779283e+00 1.108040e+01 2.636484e+00
#> [2031] 3.679261e+01 3.676665e+01 4.462844e+01 9.578661e+00 2.663697e+00
#> [2036] 4.456650e+00 3.663382e+01 3.660666e+01 5.980624e+00 2.691244e+00
#> [2041] 2.696793e+00 2.534870e+00 3.561614e+01 5.096055e+01 3.556906e+01
#> [2046] 2.556955e+00 2.562509e+00 2.617941e+00 2.623685e+00 3.158381e+00
#> [2051] 4.656984e+00 4.366774e+00 7.836641e+01 1.411149e+01 1.985042e+01
#> [2056] 2.847422e+01 3.549173e+01 2.979143e+02 2.725783e+02 2.898579e+02
#> [2061] 1.252670e+02 1.860939e+02 1.211423e+01 1.010815e+02 7.560581e+01
#> [2066] 7.285304e+01 5.858183e+00 5.872986e+00 6.171602e+00 8.842762e+01
#> [2071] 6.764396e+00 6.472499e+00 1.030934e+01 1.469641e+01 1.199702e+02
#> [2076] 1.368330e+01 1.007560e+02 1.033399e+01 6.397694e+00 6.272403e+00
#> [2081] 2.790250e+00 3.419992e+01 3.417157e+01 3.414304e+01 3.411434e+01
#> [2086] 2.698999e+00 2.705043e+00 3.402715e+01 2.717171e+00 3.455618e+01
#> [2091] 3.452233e+01 3.448832e+01 3.445415e+01 4.124096e+01 4.869833e+01
#> [2096] 3.741404e+01 5.055598e+01 4.376007e+01 2.936736e+00 4.951604e+01
#> [2101] 3.881124e+01 5.023351e+01 4.844653e+01 5.244628e+01 4.836050e+01
#> [2106] 4.995098e+01 3.474104e+01 3.469896e+01 4.918090e+01 4.945389e+01
#> [2111] 4.893789e+01 4.324607e+01 1.778214e+01 3.487374e+00 3.493922e+00
#> [2116] 3.500482e+00 3.507053e+00 3.513634e+00 3.520226e+00 3.526829e+00
#> [2121] 3.533443e+00 3.540067e+00 3.546702e+00 3.553347e+00 3.560003e+00
#> [2126] 3.501842e+01 1.736281e+01 3.753012e+00 3.759697e+00 3.766393e+00
#> [2131] 3.773097e+00 3.779811e+00 3.786534e+00 3.793267e+00 3.800009e+00
#> [2136] 3.806760e+00 3.813520e+00 3.822739e+00 3.829517e+00 3.836304e+00
#> [2141] 3.843099e+00 3.849903e+00 1.434969e+01 1.904832e+01 9.745676e+00
#> [2146] 3.877206e+00 3.884053e+00 3.890908e+00 3.897771e+00 4.187238e+00
#> [2151] 4.194039e+00 4.200848e+00 1.461425e+01 4.214484e+00 4.221312e+00
#> [2156] 4.228147e+00 4.234987e+00 4.241834e+00 4.248687e+00 4.255546e+00
#> [2161] 4.262411e+00 4.321476e+00 4.328331e+00 4.335191e+00 4.342057e+00
#> [2166] 4.348927e+00 4.355803e+00 4.362683e+00 4.369569e+00 4.376459e+00
#> [2171] 4.383354e+00 4.390254e+00 4.397157e+00 4.452268e+00 4.459156e+00
#> [2176] 4.466049e+00 4.472945e+00 4.479844e+00 4.486748e+00 4.493654e+00
#> [2181] 4.500564e+00 4.507477e+00 4.514394e+00 4.521313e+00 4.528235e+00
#> [2186] 3.508238e-01 3.519446e-01 3.530688e-01 3.541965e-01 3.553276e-01
#> [2191] 3.564621e-01 3.576001e-01 3.587416e-01 3.598866e-01 3.610351e-01
#> [2196] 3.621870e-01 3.672907e-01 3.684598e-01 3.696325e-01 3.708087e-01
#> [2201] 3.719885e-01 3.731719e-01 3.743588e-01 3.755493e-01 3.767435e-01
#> [2206] 1.713157e+01 8.716262e+00 8.724218e+00 1.100151e+01 1.273483e+01
#> [2211] 8.786676e+00 1.698301e+01 1.750177e+01 8.809123e+00 1.203116e+00
#> [2216] 5.113214e-01 3.955400e-01 3.967921e-01 3.980479e-01 5.177124e-01
#> [2221] 4.048457e-01 4.061235e-01 4.074051e-01 4.086904e-01 4.099795e-01
#> [2226] 4.112724e-01 4.125691e-01 4.138696e-01 4.151740e-01 4.164822e-01
#> [2231] 4.177942e-01 4.191100e-01 4.249027e-01 7.130220e-01 9.019301e+00
#> [2236] 1.240476e+01 1.348189e+01 4.316147e-01 1.239235e+01 1.531203e+01
#> [2241] 1.238363e+01 8.949724e-01 2.641883e+00 1.868202e+00 4.458294e-01
#> [2246] 4.472225e-01 4.486195e-01 4.500205e-01 4.514255e-01 4.528345e-01
#> [2251] 4.542475e-01 4.556646e-01 4.570857e-01 4.585108e-01 4.599399e-01
#> [2256] 4.613731e-01 4.676467e-01 7.038011e-01 4.705566e-01 1.649230e+00
#> [2261] 4.734829e-01 4.749521e-01 4.764255e-01 4.779030e-01 2.023397e+00
#> [2266] 1.550671e+01 2.571565e+00 1.440590e+01 9.250022e+00 1.044242e+01
#> [2271] 9.255213e+00 9.257698e+00 1.326316e+01 1.515311e+01 1.186321e+00
#> [2276] 1.110454e+01 1.999692e+00 5.034135e-01 1.523019e+01 1.414046e+01
#> [2281] 5.132288e-01 5.148035e-01 5.163824e-01 5.179656e-01 5.195531e-01
#> [2286] 5.211448e-01 5.227408e-01 5.243410e-01 5.259456e-01 5.275544e-01
#> [2291] 5.291675e-01 5.307849e-01 5.377244e-01 5.393623e-01 9.684783e-01
#> [2296] 8.094876e-01 1.667585e+00 8.141771e-01 5.476169e-01 7.075237e-01
#> [2301] 5.509490e-01 5.526216e-01 5.542985e-01 5.559797e-01 7.232757e-01
#> [2306] 5.635337e-01 1.008568e+00 5.669451e-01 5.686573e-01 1.448675e+00
#> [2311] 9.427545e-01 5.738201e-01 5.755498e-01 5.772839e-01 1.031058e+00
#> [2316] 5.807652e-01 8.739616e-01 5.898739e-01 9.355319e+00 9.353582e+00
#> [2321] 9.351774e+00 9.349895e+00 5.987579e-01 6.005479e-01 6.023422e-01
#> [2326] 6.041410e-01 6.059442e-01 6.077518e-01 6.153723e-01 2.129316e+00
#> [2331] 6.190337e-01 6.208710e-01 6.227127e-01 8.014039e-01 6.264093e-01
#> [2336] 6.282642e-01 6.301236e-01 6.319873e-01 8.128889e-01 6.357280e-01
#> [2341] 6.468796e-01 6.487795e-01 6.506838e-01 6.525925e-01 6.545056e-01
#> [2346] 6.564231e-01 6.583450e-01 6.602713e-01 6.622019e-01 6.641370e-01
#> [2351] 6.660764e-01 6.680202e-01 6.766161e-01 6.785814e-01 6.805511e-01
#> [2356] 6.825251e-01 6.845035e-01 6.864862e-01 6.884733e-01 6.904647e-01
#> [2361] 6.924604e-01 6.944605e-01 6.964649e-01 6.984736e-01 7.733508e-01
#> [2366] 7.759217e-01 7.785009e-01 7.810883e-01 7.836840e-01 7.862880e-01
#> [2371] 7.889004e-01 7.915211e-01 7.941502e-01 7.967877e-01 2.821909e+00
#> [2376] 2.352741e+00 2.505654e+00 2.315119e+00 8.196400e-01 8.223572e-01
#> [2381] 8.250830e-01 8.278175e-01 8.305607e-01 1.407682e+00 1.830363e+00
#> [2386] 8.388426e-01 8.416208e-01 8.534740e-01 8.562969e-01 8.591288e-01
#> [2391] 8.619696e-01 8.648195e-01 8.676783e-01 8.705461e-01 1.323065e+00
#> [2396] 8.763090e-01 1.612701e+00 8.821082e-01 1.150510e+00 8.966165e-01
#> [2401] 8.995739e-01 1.366439e+00 1.176906e+00 9.085019e-01 9.114966e-01
#> [2406] 9.145006e-01 9.175141e-01 9.205370e-01 9.235693e-01 9.266111e-01
#> [2411] 9.296624e-01 9.421625e-01 9.452606e-01 9.483684e-01 9.514858e-01
#> [2416] 9.546129e-01 9.577498e-01 9.608963e-01 9.640526e-01 9.672187e-01
#> [2421] 9.703946e-01 9.735803e-01 9.767758e-01 9.896092e-01 9.928526e-01
#> [2426] 9.961060e-01 9.993694e-01 1.002643e+00 1.005926e+00 1.009220e+00
#> [2431] 1.012524e+00 1.015838e+00 1.019162e+00 1.022496e+00 1.025840e+00
#> [2436] 1.068344e+00 8.237836e-01 8.265058e-01 2.112997e+00 8.319765e-01
#> [2441] 8.347248e-01 1.538857e+00 8.402479e-01 8.430225e-01 8.458060e-01
#> [2446] 8.485983e-01 8.560004e-01 8.588241e-01 8.616566e-01 8.644981e-01
#> [2451] 8.673487e-01 8.702082e-01 8.730768e-01 8.759544e-01 8.788411e-01
#> [2456] 8.817369e-01 8.846419e-01 8.875560e-01 8.904793e-01 8.934118e-01
#> [2461] 8.963535e-01 8.993044e-01 9.022647e-01 9.052342e-01 9.082130e-01
#> [2466] 9.112012e-01 9.141988e-01 9.172057e-01 9.202221e-01 9.232479e-01
#> [2471] 1.917347e+00 1.922172e+00 5.006707e+01 5.341470e+01 5.834721e+01
#> [2476] 7.619179e+00 3.997692e+00 6.438086e+00 1.956318e+00 7.438170e+00
#> [2481] 1.966193e+00 4.337136e+01 4.926433e+00 6.366231e+00 6.105832e+00
#> [2486] 1.998840e+00 7.556482e+00 2.008918e+00 6.909322e+00 6.067109e+00
#> [2491] 2.024135e+00 3.924575e+00 2.034347e+00 6.593621e+00 5.938912e+00
#> [2496] 6.349759e+00 2.061844e+00 2.067031e+00 2.072232e+00 5.886652e+00
#> [2501] 4.812831e+00 5.139569e+00 8.845636e+00 2.098438e+00 4.853092e+00
#> [2506] 4.999243e+01 4.908610e+01 4.733111e+01 7.293515e+00 4.895819e+01
#> [2511] 5.070566e+01 5.419663e+00 2.788619e+00 4.861429e+01 7.215114e+00
#> [2516] 9.962029e+00 2.179815e+00 2.206171e+00 4.612599e+01 7.717487e+00
#> [2521] 9.161283e+00 4.943247e+01 4.328081e+01 1.134287e+01 1.293344e+01
#> [2526] 5.471168e+00 7.428966e+00 9.480803e+00 3.943074e+01 1.070868e+01
#> [2531] 7.142744e+00 3.811307e+01 3.280739e+01 2.327692e+00 3.277055e+01
#> [2536] 3.275182e+01 2.344985e+00 4.943562e+00 5.685386e+00 3.267491e+01
#> [2541] 2.368234e+00 2.415292e+00 2.421186e+00 6.141536e+00 2.433016e+00
#> [2546] 2.438951e+00 7.256707e+00 4.319345e+01 8.233194e+00 3.955491e+01
#> [2551] 5.910483e+00 3.739813e+01 4.948663e+00 3.759193e+00 8.935532e+00
#> [2556] 3.263283e+01 4.582916e+01 4.404645e+01 1.358074e+01 3.253107e+01
#> [2561] 5.958109e+00 3.415472e+00 3.507085e+00 1.982696e+01 1.586157e+01
#> [2566] 1.997067e+01 5.061672e+01 1.178864e+01 7.029503e+00 4.605900e+01
#> [2571] 3.928048e+00 3.248864e+00 3.938220e+00 4.727199e+00 7.405983e+00
#> [2576] 1.343898e+01 1.401668e+01 8.763840e+00 7.015121e+01 3.861444e+03
#> [2581] 4.300043e+00 3.589681e+00 1.318619e+01 3.893165e+00 3.344858e+00
#> [2586] 5.443217e+01 9.466562e+00 3.647780e+01 2.508011e+00 2.825332e+00
#> [2591] 2.863212e+00 3.021377e+00 2.636883e+00 2.677476e+00 2.665957e+00
#> [2596] 2.665263e+00 2.781478e+00 2.866353e+00 2.734507e+00 2.733591e+00
#> [2601] 2.826216e+00 2.956108e+00 3.015231e+00 2.798078e+00 2.600929e+00
#> [2606] 2.582675e+00 2.562516e+00 2.570212e+00 2.653521e+00 2.872856e+00
#> [2611] 3.050463e+00 3.215034e+00 3.152959e+00 3.868719e-01 3.880821e-01
#> [2616] 3.892959e-01 3.905134e-01 1.457891e+00 3.929593e-01 3.941878e-01
#> [2621] 3.954200e-01 3.966558e-01 3.978954e-01 3.991386e-01 4.191655e-01
#> [2626] 4.204597e-01 4.217576e-01 4.230594e-01 4.243651e-01 4.256745e-01
#> [2631] 4.269879e-01 4.283051e-01 4.296261e-01 4.309511e-01 4.322799e-01
#> [2636] 4.336126e-01 4.266465e-01 4.279681e-01 4.292936e-01 4.306229e-01
#> [2641] 4.319562e-01 4.332934e-01 4.346344e-01 4.359794e-01 4.373283e-01
#> [2646] 4.386811e-01 4.400378e-01 4.413985e-01 4.487476e-01 6.773207e-01
#> [2651] 4.515160e-01 6.813472e-01 4.543003e-01 4.556985e-01 4.571007e-01
#> [2656] 4.585069e-01 4.599171e-01 4.613314e-01 4.627497e-01 4.641720e-01
#> [2661] 4.719798e-01 4.734244e-01 4.748732e-01 4.763261e-01 4.777831e-01
#> [2666] 4.792442e-01 4.807094e-01 4.821787e-01 4.836522e-01 4.851298e-01
#> [2671] 4.866115e-01 4.880974e-01 4.964067e-01 4.979157e-01 4.994290e-01
#> [2676] 5.009464e-01 5.024681e-01 7.554896e-01 5.055240e-01 5.070582e-01
#> [2681] 5.085967e-01 5.101394e-01 5.116864e-01 5.132375e-01 5.219805e-01
#> [2686] 5.235554e-01 9.448674e-01 7.882808e-01 5.283060e-01 5.298980e-01
#> [2691] 5.314944e-01 5.330951e-01 5.347001e-01 5.363093e-01 5.379229e-01
#> [2696] 5.395408e-01 5.510490e-01 5.526959e-01 5.543472e-01 1.800313e+00
#> [2701] 5.576629e-01 5.593272e-01 5.609960e-01 5.626691e-01 5.643465e-01
#> [2706] 5.660284e-01 5.677146e-01 5.694052e-01 5.784857e-01 5.801998e-01
#> [2711] 5.819183e-01 5.836413e-01 5.853686e-01 5.871004e-01 5.888366e-01
#> [2716] 5.905772e-01 5.923222e-01 5.940717e-01 5.958255e-01 5.975838e-01
#> [2721] 6.070462e-01 6.088282e-01 6.106147e-01 6.124056e-01 6.142009e-01
#> [2726] 6.160007e-01 6.178050e-01 6.196136e-01 6.214268e-01 6.232443e-01
#> [2731] 6.250664e-01 6.268928e-01 4.760045e-01 4.774018e-01 4.788031e-01
#> [2736] 4.802084e-01 4.816178e-01 4.830312e-01 4.844487e-01 4.858703e-01
#> [2741] 4.872959e-01 4.887256e-01 4.901595e-01 4.989287e-01 5.003840e-01
#> [2746] 5.018434e-01 9.773111e+00 9.776316e+00 9.779447e+00 9.782504e+00
#> [2751] 9.785488e+00 9.788397e+00 5.121756e-01 9.793992e+00 5.151652e-01
#> [2756] 9.848956e+00 1.610005e+00 1.475954e+00 5.287558e-01 5.302871e-01
#> [2761] 5.318226e-01 5.333624e-01 5.349064e-01 5.364547e-01 5.380073e-01
#> [2766] 5.395641e-01 5.411253e-01 5.502455e-01 5.518282e-01 5.534152e-01
#> [2771] 5.550065e-01 5.566021e-01 5.582021e-01 5.598064e-01 5.614150e-01
#> [2776] 5.630280e-01 5.646453e-01 5.662669e-01 5.678930e-01 5.769978e-01
#> [2781] 5.786450e-01 5.802966e-01 5.819526e-01 5.836130e-01 5.852777e-01
#> [2786] 5.869469e-01 5.886205e-01 5.902985e-01 5.919809e-01 5.936677e-01
#> [2791] 5.953589e-01 6.045541e-01 6.062663e-01 6.079830e-01 6.097041e-01
#> [2796] 6.114296e-01 6.131596e-01 6.148940e-01 6.166329e-01 6.183762e-01
#> [2801] 6.201240e-01 6.218762e-01 6.236329e-01 1.121938e+00 1.123772e+00
#> [2806] 1.125609e+00 1.127450e+00 1.129296e+00 1.131145e+00 1.132999e+00
#> [2811] 1.134856e+00 1.136718e+00 1.138583e+00 1.140453e+00 1.175166e+00
#> [2816] 1.177044e+00 1.178925e+00 1.180810e+00 1.182699e+00 1.184592e+00
#> [2821] 1.186489e+00 1.188389e+00 1.190294e+00 1.192202e+00 1.194115e+00
#> [2826] 1.196031e+00 1.227795e+00 1.229717e+00 1.231642e+00 1.233572e+00
#> [2831] 1.235505e+00 1.237442e+00 1.239382e+00 1.241327e+00 1.243275e+00
#> [2836] 1.245226e+00 1.247182e+00 1.249141e+00 1.242007e+00 1.243975e+00
#> [2841] 1.245946e+00 1.247920e+00 1.249899e+00 1.251881e+00 1.253866e+00
#> [2846] 1.255855e+00 1.257848e+00 1.259845e+00 1.261845e+00 1.263848e+00
#> [2851] 1.292261e+00 1.294268e+00 1.296278e+00 1.298292e+00 1.300309e+00
#> [2856] 1.302329e+00 1.304353e+00 1.306380e+00 1.308410e+00 1.310444e+00
#> [2861] 1.312481e+00 1.314522e+00 1.343611e+00 1.345652e+00 1.347696e+00
#> [2866] 1.349744e+00 1.351795e+00 1.353849e+00 1.355906e+00 1.357966e+00
#> [2871] 1.360029e+00 1.362095e+00 1.364164e+00 1.366236e+00 1.420538e+00
#> [2876] 1.422601e+00 1.424667e+00 1.426735e+00 1.428806e+00 1.430880e+00
#> [2881] 1.432957e+00 1.435036e+00 1.437118e+00 1.439203e+00 1.441290e+00
#> [2886] 1.443380e+00 3.860174e-01 3.872255e-01 3.884373e-01 3.896528e-01
#> [2891] 3.908719e-01 3.920946e-01 3.933211e-01 3.945512e-01 3.957850e-01
#> [2896] 3.970225e-01 3.982637e-01 4.051441e-01 4.064060e-01 4.076716e-01
#> [2901] 4.089411e-01 4.102143e-01 4.114912e-01 4.127720e-01 4.140565e-01
#> [2906] 4.153449e-01 4.166371e-01 4.179330e-01 4.192328e-01 4.256778e-01
#> [2911] 4.269972e-01 4.283204e-01 4.296476e-01 4.309786e-01 4.323135e-01
#> [2916] 4.336523e-01 4.349950e-01 4.363416e-01 9.179478e+00 4.390467e-01
#> [2921] 4.404051e-01 4.475674e-01 4.489470e-01 4.503305e-01 4.517180e-01
#> [2926] 4.531094e-01 4.545049e-01 4.559044e-01 4.573079e-01 4.587154e-01
#> [2931] 4.601270e-01 4.615426e-01 4.629622e-01 1.408553e-01 1.413367e-01
#> [2936] 1.418198e-01 1.423045e-01 1.427908e-01 1.432788e-01 1.437684e-01
#> [2941] 1.442596e-01 5.948977e-01 1.452470e-01 1.457431e-01 1.468127e-01
#> [2946] 1.473141e-01 1.478172e-01 1.483220e-01 1.488284e-01 1.493365e-01
#> [2951] 1.498464e-01 1.503579e-01 1.508711e-01 1.513861e-01 1.519028e-01
#> [2956] 1.524212e-01 1.544532e-01 1.549801e-01 1.555087e-01 1.560391e-01
#> [2961] 1.565713e-01 1.571052e-01 1.576409e-01 1.581785e-01 1.587178e-01
#> [2966] 1.592588e-01 1.598017e-01 1.603464e-01 1.453909e+00 1.458115e+00
#> [2971] 1.462334e+00 1.466564e+00 1.470807e+00 1.475063e+00 1.479330e+00
#> [2976] 1.483610e+00 1.487903e+00 1.492207e+00 1.496525e+00 4.020482e+00
#> [2981] 2.970561e+00 1.531790e+00 1.536195e+00 1.540612e+00 1.545042e+00
#> [2986] 1.549485e+00 1.553940e+00 1.558408e+00 1.562889e+00 1.567382e+00
#> [2991] 1.571888e+00 1.599228e+00 1.603797e+00 1.608379e+00 1.612974e+00
#> [2996] 1.617582e+00 1.622203e+00 1.626837e+00 1.631484e+00 1.636143e+00
#> [3001] 1.640816e+00 1.645501e+00 1.650200e+00 1.678085e+00 1.682847e+00
#> [3006] 1.687622e+00 1.692410e+00 1.697212e+00 1.702026e+00 1.706854e+00
#> [3011] 1.711695e+00 1.716549e+00 1.721417e+00 1.726297e+00 1.731191e+00
#> [3016] 1.760243e+00 1.765202e+00 1.770173e+00 1.775158e+00 1.780157e+00
#> [3021] 1.785168e+00 3.065691e+01 1.795232e+00 3.065521e+01 3.065402e+01
#> [3026] 4.765512e+01 3.065096e+01 1.833361e+00 1.838500e+00 1.843652e+00
#> [3031] 1.848818e+00 3.958288e+01 1.859189e+00 1.864396e+00 1.869615e+00
#> [3036] 3.860208e+01 4.159725e+01 3.750577e+01 5.817927e+00 4.817450e+01
#> [3041] 4.478136e+01 2.885423e+00 4.264224e+00 3.711084e+00 4.304882e+01
#> [3046] 1.292522e+01 8.653185e+00 1.964538e+00 8.128791e+00 3.532642e+00
#> [3051] 4.345578e+00 4.050929e+01 2.017807e+00 2.023361e+00 2.028929e+00
#> [3056] 2.034511e+00 2.040106e+00 2.045715e+00 2.051337e+00 2.056973e+00
#> [3061] 2.062623e+00 2.068287e+00 2.073965e+00 2.089940e+00 2.095659e+00
#> [3066] 2.101392e+00 2.107139e+00 2.112899e+00 2.118673e+00 2.124461e+00
#> [3071] 2.130262e+00 2.136077e+00 2.141906e+00 2.147749e+00 2.153605e+00
#> [3076] 2.187700e+00 2.193621e+00 2.199556e+00 2.205505e+00 4.427615e+01
#> [3081] 3.614352e+01 9.265375e+00 2.229435e+00 3.494291e+01 3.910431e+01
#> [3086] 3.045504e+01 2.253584e+00 3.049452e+01 2.294631e+00 2.300765e+00
#> [3091] 2.306914e+00 2.313075e+00 2.319250e+00 2.325439e+00 2.331641e+00
#> [3096] 2.337856e+00 2.344085e+00 2.350328e+00 2.356583e+00 2.393005e+00
#> [3101] 2.399323e+00 2.405654e+00 2.411999e+00 2.418357e+00 2.424728e+00
#> [3106] 2.431113e+00 2.437510e+00 2.443921e+00 2.450345e+00 2.456782e+00
#> [3111] 2.463232e+00 1.044242e+00 1.047573e+00 1.050914e+00 1.054266e+00
#> [3116] 1.057628e+00 6.664184e+00 1.064383e+00 1.067776e+00 1.071180e+00
#> [3121] 5.889512e+00 1.078018e+00 1.091221e+00 1.094692e+00 1.098173e+00
#> [3126] 1.101664e+00 1.105167e+00 1.108679e+00 1.112203e+00 1.115738e+00
#> [3131] 1.119283e+00 1.122839e+00 1.126405e+00 1.129983e+00 1.143545e+00
#> [3136] 1.147169e+00 1.150805e+00 1.154451e+00 1.158108e+00 1.161777e+00
#> [3141] 1.165456e+00 1.169146e+00 1.172848e+00 1.176561e+00 1.180284e+00
#> [3146] 1.184019e+00 1.186978e+00 1.190734e+00 1.194500e+00 1.198278e+00
#> [3151] 1.202067e+00 1.205868e+00 1.209680e+00 1.213503e+00 1.217337e+00
#> [3156] 1.221183e+00 1.225040e+00 1.228909e+00 1.339834e+00 1.343832e+00
#> [3161] 1.347841e+00 1.351861e+00 1.355894e+00 1.359939e+00 1.363995e+00
#> [3166] 1.368063e+00 2.970977e+00 1.376236e+00 1.380340e+00 1.398692e+00
#> [3171] 1.402847e+00 1.407015e+00 1.411196e+00 1.415388e+00 1.419592e+00
#> [3176] 1.423809e+00 1.428038e+00 1.432279e+00 1.436532e+00 1.440798e+00
#> [3181] 1.445076e+00 1.463546e+00 1.467875e+00 1.472217e+00 1.476572e+00
#> [3186] 1.480939e+00 1.485318e+00 1.489710e+00 1.494115e+00 1.498532e+00
#> [3191] 1.502962e+00 1.507404e+00 1.511859e+00 1.329411e+01 1.327896e+01
#> [3196] 1.326377e+01 1.324852e+01 2.297358e+01 1.073137e+00 1.074987e+00
#> [3201] 1.076842e+00 1.078701e+00 1.080563e+00 1.082430e+00 1.114668e+00
#> [3206] 1.116545e+00 1.118426e+00 1.120311e+00 1.122200e+00 1.124093e+00
#> [3211] 6.136550e+00 1.127891e+00 1.129796e+00 1.131705e+00 1.133618e+00
#> [3216] 1.135535e+00 1.104513e+00 1.106437e+00 1.108365e+00 1.110296e+00
#> [3221] 1.112232e+00 1.114172e+00 1.116116e+00 1.118063e+00 1.120015e+00
#> [3226] 1.277387e+01 1.123930e+00 1.125894e+00 1.157660e+00 1.159632e+00
#> [3231] 2.334775e+00 1.163588e+00 1.165571e+00 1.167559e+00 1.169550e+00
#> [3236] 1.171545e+00 1.173544e+00 1.175546e+00 1.177553e+00 1.179563e+00
#> [3241] 1.212377e+00 1.563696e+00 1.216413e+00 1.218436e+00 1.220463e+00
#> [3246] 1.222494e+00 1.224528e+00 1.226566e+00 1.228607e+00 1.230652e+00
#> [3251] 1.232701e+00 1.234753e+00 1.269552e+00 1.271607e+00 1.273665e+00
#> [3256] 1.275727e+00 1.277792e+00 1.279861e+00 1.281933e+00 1.284008e+00
#> [3261] 1.286086e+00 1.288168e+00 1.290253e+00 1.292341e+00 1.324095e+00
#> [3266] 1.326184e+00 1.328276e+00 1.330371e+00 1.332469e+00 1.334570e+00
#> [3271] 1.336674e+00 1.338782e+00 1.340892e+00 1.343005e+00 2.186720e+00
#> [3276] 1.347240e+00 1.340341e+00 1.342468e+00 1.344598e+00 1.346731e+00
#> [3281] 1.348867e+00 1.351005e+00 1.353147e+00 1.355291e+00 1.357438e+00
#> [3286] 1.359587e+00 1.361740e+00 1.363895e+00 1.392179e+00 3.678552e+00
#> [3291] 1.396486e+00 2.257076e+00 1.400803e+00 7.389575e+00 2.436993e+00
#> [3296] 7.373692e+00 4.384960e+00 1.411638e+00 1.413812e+00 1.415988e+00
#> [3301] 1.444832e+00 1.447002e+00 1.449175e+00 1.451349e+00 1.453526e+00
#> [3306] 1.455704e+00 1.457885e+00 1.460067e+00 1.462251e+00 1.464438e+00
#> [3311] 1.466626e+00 1.468816e+00 1.522277e+00 1.524445e+00 1.526615e+00
#> [3316] 1.528786e+00 1.530959e+00 1.533132e+00 1.535308e+00 1.537484e+00
#> [3321] 1.539662e+00 1.541841e+00 1.544022e+00 1.546203e+00 1.582261e+00
#> [3326] 1.584425e+00 1.154304e+01 3.226041e+00 1.590920e+00 1.147318e+01
#> [3331] 1.595254e+00 1.597422e+00 1.140345e+01 1.601761e+00 1.135705e+01
#> [3336] 1.133387e+01 1.139007e+01 1.645463e+00 1.647610e+00 1.649757e+00
#> [3341] 1.651905e+00 1.654052e+00 1.656200e+00 1.658348e+00 1.660496e+00
#> [3346] 1.117737e+01 1.115384e+01 1.666939e+00 1.118187e+01 1.115786e+01
#> [3351] 1.113387e+01 1.110992e+01 1.713183e+00 1.715299e+00 1.103819e+01
#> [3356] 1.101434e+01 1.099051e+01 1.096671e+01 1.094294e+01 1.727980e+00
#> [3361] 1.766375e+00 1.768451e+00 1.770525e+00 1.772598e+00 1.774670e+00
#> [3366] 1.776740e+00 1.778809e+00 1.780877e+00 1.782943e+00 1.785007e+00
#> [3371] 1.787070e+00 1.789131e+00 1.828177e+00 1.072125e+01 1.069694e+01
#> [3376] 1.067266e+01 1.836238e+00 1.062421e+01 1.060004e+01 1.057591e+01
#> [3381] 1.844264e+00 1.846265e+00 1.848263e+00 1.850259e+00 1.889049e+00
#> [3386] 1.049414e+01 1.046978e+01 1.044547e+01 1.042119e+01 1.039696e+01
#> [3391] 1.037277e+01 1.034861e+01 1.032450e+01 1.030042e+01 1.908378e+00
#> [3396] 1.025239e+01 1.715246e+00 1.719842e+00 1.724451e+00 1.729073e+00
#> [3401] 1.733707e+00 1.738355e+00 1.743015e+00 1.747689e+00 1.752375e+00
#> [3406] 1.757075e+00 1.761788e+00 1.737505e+00 1.742206e+00 1.746920e+00
#> [3411] 1.751647e+00 1.756388e+00 1.761141e+00 1.765907e+00 1.770687e+00
#> [3416] 1.775479e+00 1.780285e+00 1.785104e+00 1.789936e+00 1.866191e+00
#> [3421] 1.871140e+00 1.876102e+00 1.881078e+00 1.559626e+00 1.519140e+00
#> [3426] 1.458653e+00 1.451171e+00 1.454329e+00 1.448385e+00 1.451176e+00
#> [3431] 1.454342e+00 1.482550e+00 1.495137e+00 1.490930e+00 1.506822e+00
#> [3436] 1.505490e+00 1.503674e+00 1.511378e+00 1.514733e+00 1.494344e+00
#> [3441] 1.497592e+00 1.528963e+00 1.596187e+00 1.853161e+00 1.857920e+00
#> [3446] 1.862691e+00 1.867475e+00 4.605513e+01 4.218881e+01 3.259871e+01
#> [3451] 1.886745e+00 3.259579e+01 1.896459e+00 4.585493e+00 4.964080e+01
#> [3456] 1.931776e+00 1.936715e+00 1.941667e+00 1.946632e+00 1.951611e+00
#> [3461] 1.956603e+00 1.961608e+00 1.966627e+00 1.971659e+00 4.891815e+00
#> [3466] 4.429568e+00 2.007452e+00 2.012559e+00 2.017680e+00 2.022814e+00
#> [3471] 2.027962e+00 2.033124e+00 2.038298e+00 2.043487e+00 2.048689e+00
#> [3476] 2.053904e+00 2.059133e+00 2.064376e+00 2.090828e+00 2.096120e+00
#> [3481] 2.101424e+00 2.106743e+00 2.112075e+00 2.117420e+00 2.122779e+00
#> [3486] 2.128152e+00 2.133539e+00 2.138939e+00 2.144353e+00 2.149780e+00
#> [3491] 3.329685e+01 3.329326e+01 3.328943e+01 3.328538e+01 3.328110e+01
#> [3496] 1.982268e+00 1.987198e+00 1.992143e+00 3.326170e+01 4.868764e+01
#> [3501] 5.516026e+00 3.338755e+01 3.338066e+01 3.337355e+01 2.050676e+00
#> [3506] 3.335865e+01 2.060836e+00 2.065936e+00 2.071049e+00 3.394053e+01
#> [3511] 2.126987e+00 2.132288e+00 2.137604e+00 5.992355e+01 7.383168e+00
#> [3516] 7.387201e+00 7.391237e+00 7.395276e+00 7.399318e+00 5.912556e+01
#> [3521] 7.407411e+00 8.791919e+01 8.523784e+01 6.959023e+01 6.456467e+01
#> [3526] 7.757024e+01 5.930759e+01 5.917013e+01 7.495630e+01 7.730331e+00
#> [3531] 8.101277e+00 8.125491e+00 6.102484e+01 8.255800e+00 6.176091e+01
#> [3536] 9.089271e+00 9.673524e+00 6.851179e+01 9.805363e+00 6.838124e+01
#> [3541] 1.213601e+01 1.084071e+01 2.982023e+01 9.582683e+00 8.345173e+01
#> [3546] 7.666421e+00 6.092158e+01 2.380123e+01 7.988388e+00 7.922204e+00
#> [3551] 7.814988e+00 7.779814e+00 7.782923e+00 7.777960e+00 7.779952e+00
#> [3556] 8.120923e+00 8.230715e+00 2.028297e+00 1.537140e+00 1.466732e+00
#> [3561] 1.407013e+00 1.402325e+00 1.394462e+00 1.405847e+00 1.349246e+00
#> [3566] 1.348866e+00 1.246670e+00 1.251889e+00 7.141899e-01 5.641281e-01
#> [3571] 4.716560e-01 4.809227e-01 6.131038e+00 2.783180e+00 2.145959e+01
#> [3576] 2.785408e+00 2.134524e+01 2.787635e+00 2.788747e+00 2.789860e+00
#> [3581] 9.564626e+00 4.628451e+00 2.100410e+01 2.922741e+00 2.923756e+00
#> [3586] 2.924769e+00 2.925782e+00 2.926794e+00 2.927804e+00 2.928813e+00
#> [3591] 2.929822e+00 2.930828e+00 2.931834e+00 2.932838e+00 2.933841e+00
#> [3596] 3.064779e+00 3.065673e+00 3.066566e+00 3.067457e+00 3.068346e+00
#> [3601] 3.069233e+00 3.070118e+00 3.071001e+00 3.071882e+00 3.072761e+00
#> [3606] 3.073637e+00 3.074511e+00 2.782066e+00 2.783180e+00 2.145959e+01
#> [3611] 2.785408e+00 2.134524e+01 2.787635e+00 3.606939e+00 2.789860e+00
#> [3616] 5.330767e+00 2.792083e+00 2.100410e+01 2.922741e+00 2.923756e+00
#> [3621] 2.924769e+00 2.925782e+00 2.926794e+00 2.927804e+00 2.928813e+00
#> [3626] 2.929822e+00 2.100930e+01 2.931834e+00 2.932838e+00 2.933841e+00
#> [3631] 3.064779e+00 3.065673e+00 3.066566e+00 3.067457e+00 3.068346e+00
#> [3636] 3.069233e+00 3.070118e+00 3.071001e+00 3.071882e+00 3.072761e+00
#> [3641] 3.073637e+00 3.074511e+00 2.228871e+01 1.415866e+01 1.413877e+01
#> [3646] 1.411885e+01 1.409888e+01 1.407888e+01 1.405884e+01 1.403877e+01
#> [3651] 1.401865e+01 1.399850e+01 1.397831e+01 3.182099e+00 3.187517e+00
#> [3656] 3.192947e+00 3.198390e+00 3.203846e+00 3.209314e+00 3.214796e+00
#> [3661] 3.220289e+00 3.225796e+00 1.022107e+01 3.236847e+00 7.726342e+00
#> [3666] 6.056029e+00 5.596044e+00 6.071997e+00 3.362044e+00 3.367658e+00
#> [3671] 3.373284e+00 5.076975e+00 4.382218e+00 5.091650e+00 8.546182e+00
#> [3676] 3.401603e+00 3.442224e+00 3.447938e+00 3.453665e+00 3.459403e+00
#> [3681] 3.465154e+00 3.470917e+00 3.476692e+00 3.482479e+00 3.488279e+00
#> [3686] 3.494091e+00 3.499914e+00 3.505750e+00 3.688659e+00 3.694512e+00
#> [3691] 3.700377e+00 3.706254e+00 3.712142e+00 3.718041e+00 3.723952e+00
#> [3696] 3.729875e+00 3.735809e+00 3.741755e+00 3.747711e+00 3.753680e+00
#> [3701] 3.848003e+00 3.853415e+00 3.858838e+00 3.864274e+00 3.869721e+00
#> [3706] 3.875179e+00 3.880649e+00 3.886131e+00 7.520966e+00 1.571644e+01
#> [3711] 5.058431e+00 4.021236e+00 4.026760e+00 4.032295e+00 4.037840e+00
#> [3716] 4.043398e+00 4.048966e+00 4.054545e+00 4.060136e+00 4.065738e+00
#> [3721] 4.326123e+01 4.076975e+00 4.082609e+00 4.215357e+00 4.220988e+00
#> [3726] 4.226631e+00 4.232283e+00 4.237947e+00 4.243621e+00 4.249305e+00
#> [3731] 4.255000e+00 4.260706e+00 4.266422e+00 4.272148e+00 4.277884e+00
#> [3736] 5.407263e+00 1.572490e+01 1.045036e+01 7.029353e+00 5.427309e+00
#> [3741] 1.398864e+01 1.399132e+01 9.823451e+00 5.447487e+00 1.365846e+01
#> [3746] 9.089202e+00
# }
```
