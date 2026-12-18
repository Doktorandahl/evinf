# Running an extreme value inflated negative binomial model with bootstrapping

Running an extreme value inflated negative binomial model with
bootstrapping

## Usage

``` r
evinb(
  formula_nb,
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
  max.upd.par.pl.multinomial,
  max.upd.par.nb,
  max.upd.par.pl,
  no.m.bfgs.steps.multinomial,
  no.m.bfgs.steps.nb,
  no.m.bfgs.steps.pl,
  pdf.pl.type,
  eta.int,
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

- formula_evi:

  Formula for the extreme-value inflation component of the model. If
  NULL taken as the same formula as nb, with any
  [`offset()`](https://rdrr.io/r/stats/offset.html) term stripped (an
  offset applies only where it is written explicitly, never by
  inheritance). May include its own
  [`offset()`](https://rdrr.io/r/stats/offset.html) term: the EVI logit
  is the log-odds of the extreme-value state against the count state, so
  an offset there shifts that log-odds, e.g. `offset(log(population))`
  for a probability of an extreme event that scales with exposure.

- formula_pareto:

  Formula for the pareto (extreme value) component of the model. If NULL
  taken as the same formula as nb, offset stripped as above.
  [`offset()`](https://rdrr.io/r/stats/offset.html) is **not** supported
  here (errors if present): an offset on a shape parameter has no clear
  reading.

- data:

  Data to run the model on

- bootstrap:

  Should bootstrapping be performed. Needed to obtain standard errors
  and p-values

- n_bootstraps:

  Number of bootstraps to run. For use of bootstrapped p-values, at
  least 1,000 bootstraps are recommended. For approximate p-values, a
  lower number can be sufficient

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
  `n_starts = 1`). Unused otherwise.

- control:

  An [`evinf_control()`](evinf_control.md) object holding the EM tuning
  settings.

- max.diff.par, max.no.em.steps, max.no.em.steps.warmup, c.lim,
  prune.c.range, max.upd.par.pl.multinomial, max.upd.par.nb,
  max.upd.par.pl, no.m.bfgs.steps.multinomial, no.m.bfgs.steps.nb,
  no.m.bfgs.steps.pl, pdf.pl.type, eta.int, init.Beta.multinom.PL,
  init.Beta.NB, init.Beta.PL, init.Alpha.NB, init.C:

  **Deprecated.** Pass these through `control = evinf_control(...)`;
  supplying one directly overrides the corresponding `control` element
  and emits a warning. See [`evinf_control`](evinf_control.md). Will be
  removed in a future release.

- verbose:

  Should progress be printed for the first run of evinb

## Value

An object of class 'evinb'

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
data(sim_evinb)
model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5, boot_seed = 1)
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") over the default range
# takes about 30 s on hks without a parallel plan, so this example
# searches a narrow range around the profile maximum (C_EV = 200) with the
# cheaper ascent, at the tolerance before round 13j (max.diff.par = 0.01;
# the default is 1e-3). Set future::plan(future::multisession) and drop
# `control` for the default search.
hks_mod <- evinb(
  osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
    lntpop + brv_AllLag_log + osvAllLagDum + incomp,
  formula_pareto = ~ log1p(troopLag),
  data = hks, bootstrap = FALSE,
  control = evinf_control(c_search = "ascent", c.lim = c(180, 215),
                          max.diff.par = 0.01)
)
coef(hks_mod)
#>          count_(Intercept)             count_troopLag 
#>              -5.488401e+00              -2.442033e-01 
#>            count_policeLag count_militaryobserversLag 
#>              -2.963464e+00               6.858028e+00 
#>           count_epduration               count_lntpop 
#>              -7.148171e-04               3.537594e-01 
#>       count_brv_AllLag_log         count_osvAllLagDum 
#>               3.178123e-01               2.378155e+00 
#>               count_incomp            evi_(Intercept) 
#>               1.502186e+00              -1.833087e+01 
#>               evi_troopLag              evi_policeLag 
#>              -6.581066e-02              -4.967170e+00 
#>   evi_militaryobserversLag             evi_epduration 
#>               2.895628e+00              -7.681410e-03 
#>                 evi_lntpop         evi_brv_AllLag_log 
#>               9.158218e-01               5.942267e-02 
#>           evi_osvAllLagDum                 evi_incomp 
#>               8.477851e-01               2.982927e+00 
#>         pareto_(Intercept)     pareto_log1p(troopLag) 
#>               1.562880e-01              -4.635229e-01 
#>                   alpha_nb                       c_ev 
#>               1.344670e+01               2.000000e+02 
# }

# A generalized Pareto EV state (evinf 1.1.0, experimental; see
# ?evinf_family) with the scale depending on x1, tested against the
# Pareto model.
# \donttest{
data(sim_evinb)
m_gpd <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, bootstrap = FALSE,
            family = evinf_family(ev = "gpd"), formula_scale = ~ x1,
            control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(m_gpd, component = "scale")
#> (Intercept)          x1 
#>   0.1977122  -0.1306852 
lr_test(m_gpd, restrict = "pure_pareto")
#> # A tibble: 1 × 7
#>   vars        loglik_full loglik_restricted    df statistic  prob gpd_refit
#>   <chr>             <dbl>             <dbl> <int>     <dbl> <dbl> <lgl>    
#> 1 pure_pareto      -2715.            -2715.     2    0.0664 0.967 FALSE    
# }
```
