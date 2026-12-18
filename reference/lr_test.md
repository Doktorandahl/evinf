# Likelihood ratio test for individual variables of evzinb

Likelihood ratio test for individual variables of evzinb

## Usage

``` r
lr_test(
  object,
  vars = NULL,
  single = TRUE,
  bootstrap = FALSE,
  multicore = NULL,
  ncores = NULL,
  exclude_degenerate = TRUE,
  verbose = FALSE,
  restrict = NULL
)
```

## Arguments

- object:

  EVZINB or EVINB object to perform likelihood ratio test on

- vars:

  Either a list of character vectors with variable names which to be
  restricted in the LR test or a character vector of variable names. If
  a list, each character vector of the list will be run separately,
  allowing for multiple variables to be restricted as once. If a
  character vector, parameter 'single' can be used to determine whether
  all variables in the vector should be restricted at once (single =
  FALSE) or if the variables should be restricted one by one (single =
  TRUE)

- single:

  Logical. Determining whether variables in 'vars' should be restricted
  individually (single = TRUE) or all at once (single = FALSE)

- bootstrap:

  Should LR tests be conducted on each bootstrapped sample or only on
  the original sample.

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

- exclude_degenerate:

  Logical. When `bootstrap = TRUE`, also drop bootstrap replicates
  flagged degenerate (see [`failed_bootstraps`](failed_bootstraps.md)),
  not just those that errored. Default `TRUE`.

- verbose:

  Logical. Should the function be verbose?

- restrict:

  `"pure_pareto"` (round 15 F1, for an `evinf_family(ev = "gpd")` fit)
  tests the generalized Pareto EV state against the Pareto (\\\kappa_i =
  C\_{EV}\\, i.e. every `Beta.Scale` coefficient 0) by refitting the
  model with `ev = "pareto"`; its degrees of freedom are the columns of
  the scale design. With `vars` too, both are reported, one row each.

## Value

A tibble with one row per performed LR test (with
`restrict = "pure_pareto"`, a row `vars = "pure_pareto"` and a column
`gpd_refit`), or, when `bootstrap = TRUE`, a list with the summary
tibble (`results`) and the per-bootstrap statistics (`boot_results`).

## Details

The likelihood ratio statistic is \\2(\ell\_{full} -
\ell\_{restricted})\\ and is compared to a chi-square distribution with
degrees of freedom equal to the number of design-matrix columns removed
across all model components (so a restricted four-level factor
contributes three degrees of freedom). Variables of an `ev = "gpd"`
fit's `formula_scale` are restricted like any component's.

**The pure-Pareto test** (`restrict = "pure_pareto"`). Both fits search
\\C\_{EV}\\ over the same candidate grid, each at its own optimum, so
the \\\chi^2\\ reference is conditional on that grid (and on the
threshold being estimated at all), not exact. In the null simulation of
round 15 (data from the Pareto model, n = 2000, 200 replicates; see
`inst/sim/round15_gpd_sim.R`, intercept-only `formula_scale`, df = 1)
the empirical size was 0.070 at the nominal 5% and 0.025 at 1%, with
95th and 99th percentiles of 5.4 and 7.8 against the \\\chi^2_1\\'s 3.84
and 6.63: somewhat liberal. The scale's upper bound
(`evinf_control(kappa_ceiling = )`) binds in some null fits (2 of 200
there), which puts the estimate on a boundary and makes the statistic's
null distribution a mixture rather than a \\\chi^2\\; without those fits
the size was 0.061 at 5% and 0.015 at 1%. The statistic is never
negative: the Pareto model is nested in the gpd one at the same
\\C\_{EV}\\, so if the gpd fit's log-likelihood is below the Pareto
refit's (a local optimum of the gpd fit), the gpd model is refitted at
the Pareto fit's \\C\_{EV}\\, started from its estimates with
`Beta.Scale = 0`, and that fit is used; the result's `gpd_refit` column
says when this happened (with a message). A parametric bootstrap of the
statistic is not implemented.

## Parallel processing

Bootstrap fits (and the per-bootstrap work in
[`add_bootstraps`](add_bootstraps.md), `lr_test`,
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
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
lr_test(model,'x1')
#> # A tibble: 1 × 6
#>   vars  loglik_full loglik_restricted    df statistic     prob
#>   <chr>       <dbl>             <dbl> <int>     <dbl>    <dbl>
#> 1 x1         -2431.            -2503.     4      144. 4.20e-30
# }
```
