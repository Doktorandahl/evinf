# Function to compare evzinb or evinb models with zinb and nb models

Function to compare evzinb or evinb models with zinb and nb models

## Usage

``` r
compare_models(
  object,
  nb_comparison = TRUE,
  zinb_comparison = TRUE,
  poisson_comparison = identical((object$family %||% evinf_family())$count, "poisson"),
  zip_comparison = identical((object$family %||% evinf_family())$count, "poisson"),
  hurdle_comparison = identical((object$family %||% evinf_family())$zero, "hurdle"),
  winsorize = FALSE,
  razorize = FALSE,
  cutoff_value = 10,
  init_theta = NULL,
  multicore = NULL,
  ncores = NULL
)
```

## Arguments

- object:

  A fitted evzinb or evinb model object

- nb_comparison:

  Should comparison be made with a negative binomial model?

- zinb_comparison:

  Should comparisons be made with the zinb model? Not available for
  `evinb` objects (there is no zero-inflation component); it defaults to
  `FALSE` for those, with a message, and errors if set to `TRUE`
  explicitly.

- poisson_comparison:

  Should comparison be made with a Poisson model? Defaults to `TRUE`
  when `object` was itself fitted with `family = "poisson"`, `FALSE`
  otherwise (round9 E.3); user-overridable either way.

- zip_comparison:

  Should comparisons be made with a zero-inflated Poisson (ZIP) model?
  Same default as `poisson_comparison`. Not available for `evinb`
  objects, with the same defaults-to-`FALSE`-with-a-message /
  errors-if-`TRUE` behaviour as `zinb_comparison`.

- hurdle_comparison:

  Should comparison be made with a hurdle model
  ([`hurdle`](https://rdrr.io/pkg/pscl/man/hurdle.html), count
  distribution matching `object`'s own – negative binomial or Poisson –
  and `zero.dist = "binomial"`)? Defaults to `TRUE` when `object` was
  itself fitted with `family = evinf_family(zero = "hurdle")`, `FALSE`
  otherwise (round12 B1), so the comparison table can show both what the
  extreme-value state buys over the standard toolkit model (the ZINB/ZIP
  row) and what it buys over the like-for-like hurdle. Not available for
  `evinb` objects, with the same defaults-to-`FALSE`-with-a- message /
  errors-if-`TRUE` behaviour as `zinb_comparison`. **Sign convention:**
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) fits its
  own zero-hurdle component on \\P(Y \> 0)\\, while evinf's zero
  equation (and every other competitor's zero/zero-inflation component
  in this table) models \\P(\text{zero state})\\ – the two are exact
  negations of each other on the coefficient scale, not an approximation
  (see [`evinf_family`](evinf_family.md)).
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html)/[`coefficient_extractor()`](coefficient_extractor.md)
  on the `$hurdle` slot report the zero component negated onto this same
  \\P(\text{zero state})\\ scale (round13 C1), so a side-by-side
  coefficient table's zero row reads directly against every other row –
  `coef(cmp$hurdle$full_run)` gives
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html)'s own,
  unnegated, coefficients.

- winsorize:

  Should winsorizing be done in the comparisons?

- razorize:

  Should razorizing (trimming) be done in the comparisons?

- cutoff_value:

  Integer: Which observation should be used as a basis for
  winsorizing/razorising. E.g. 10 means that everything larger than the
  10th observation will be winsorized/razorised

- init_theta:

  Optional initial value for theta in the NB specification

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

## Value

An object of class `evzinbcomp`: a list whose first element `model` is
the original evzinb/evinb model (also available as `evzinb` for
backwards compatibility), followed by the compared `nb` / `zinb` /
`hurdle` models (and their winsorized/razorized variants when
requested).

## Parallel processing

Bootstrap fits (and the per-bootstrap work in
[`add_bootstraps`](add_bootstraps.md), [`lr_test`](lr_test.md),
`compare_models`, [`predict.evzinb`](predict.evzinb.md) and
[`marginal_effects`](marginal_effects.md)) are dispatched with furrr on
top of a future plan. Set the plan once for your session and leave
`multicore` at its default:


    future::plan(future::multisession, workers = 8)
    progressr::handlers(global = TRUE)   # opt in to progress bars
    model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 1000)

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
data(genevzinb2)
model <- evzinb(y~x1+x2+x3,data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
compare_models(model)
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: alternation limit reached
#> 
#> Model comparison of evzinb
#>  Compared models: nb, zinb
#>  Number of compared models: 2
#>  Number of bootstraps:5
#> 
#> Fit summary
#>  model nobs npar logLik   aic   bic
#>  model  100   18 -251.3 538.5 585.4
#>     nb  100    4 -273.2 556.4 569.4
#>   zinb  100    9 -266.1 550.3 573.7
#> 
#> Paired bootstrap fit comparison (evinf - compared)
#>   negative median favours the extreme-value model
#> 
#>  model metric median_difference prop_evinf_better n_pairs
#>     nb    aic          -23.0900              1.00       4
#>     nb    bic           10.7700              0.25       4
#>     nb   rmse          106.8000              0.25       4
#>     nb  rmsle            0.1457              0.25       4
#>   zinb    aic          -17.6600              1.00       4
#>   zinb    bic            5.7860              0.25       4
#>   zinb   rmse          119.0000              0.00       4
#>   zinb  rmsle            0.2074              0.00       4
# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") takes about 30 s on hks
# without a parallel plan (see ?evinf_control); the ascent keeps this fast.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log + osvAllLagDum,
                  formula_pareto = ~ log1p(troopLag),
                  data = hks, n_bootstraps = 2, multicore = FALSE,
                  control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [20, 1802]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
cmp <- compare_models(hks_mod)
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: alternation limit reached
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: alternation limit reached
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: alternation limit reached
compare_fit(cmp)
#> Paired bootstrap fit comparison (evinf - compared)
#>   negative median favours the extreme-value model
#> 
#>  model metric median_difference prop_evinf_better n_pairs
#>     nb    aic        -1.620e+03                 1       2
#>     nb    bic        -1.539e+03                 1       2
#>     nb   rmse        -7.930e+10                 1       2
#>     nb  rmsle        -2.345e+00                 1       2
#>   zinb    aic        -4.460e+02                 1       2
#>   zinb    bic        -3.962e+02                 1       2
#>   zinb   rmse        -3.654e+04                 1       2
#>   zinb  rmsle        -1.752e+00                 1       2
# }
```
