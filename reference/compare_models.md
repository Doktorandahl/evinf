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
the original evzinb/evinb model (also returned for `cmp$evzinb`, its
name before 0.9.4, though stored only once), followed by the compared
`nb` / `zinb` / `hurdle` models (and their winsorized/razorized variants
when requested).

Each competitor's `full_run` and bootstrap fits are the objects
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html),
[`pscl::zeroinfl()`](https://rdrr.io/pkg/pscl/man/zeroinfl.html) etc.
return, slimmed: a fit's `call` names the function and the data the
model was fitted to (`object$call$data`), so
[`update()`](https://rdrr.io/r/stats/update.html) on a competitor refits
on that data, where it is called. A bootstrap fit was fitted to a
resample of it (rows `model$bootstraps[[i]]$boot_id`). The calls of
winsorized/razorized competitors name `data_winsor` / `data_razor`: pass
`data = cmp$nb_winsor$data` (say) to
[`update()`](https://rdrr.io/r/stats/update.html). A model fitted with
`weights =` a numeric vector gives its competitors' calls that same
`weights` expression, which
[`update()`](https://rdrr.io/r/stats/update.html) also re-evaluates
where it is called.

## Parallel processing

Bootstrap fits (and the per-bootstrap work in
[`add_bootstraps`](add_bootstraps.md), [`lr_test`](lr_test.md),
`compare_models`, [`predict.evzinb`](predict.evzinb.md) and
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
# init_theta starts glm.nb() near its estimate (about 0.29) rather than
# from a Poisson fit, which need not converge on every resample.
compare_models(model, init_theta = 0.3)
#> 
#> Model comparison of evzinb
#>  Compared models: nb, zinb
#>  Number of compared models: 2
#>  Number of bootstraps:5
#> 
#> Fit summary
#>  model nobs npar  logLik    aic    bic
#>  model 1000   18 -2431.3 4898.5 4986.9
#>     nb 1000    4 -2607.6 5225.3 5249.8
#>   zinb 1000    9 -2598.8 5215.6 5259.8
#> 
#> Paired bootstrap fit comparison (evinf - compared)
#>   negative median favours the extreme-value model
#> 
#>  model metric median_difference prop_evinf_better n_pairs
#>     nb    aic         -353.3000                 1       5
#>     nb    bic         -289.5000                 1       5
#>     nb   rmse           -0.2859                 1       5
#>     nb  rmsle           -0.1196                 1       5
#>   zinb    aic         -329.9000                 1       5
#>   zinb    bic         -285.8000                 1       5
#>   zinb   rmse           -0.2103                 1       5
#>   zinb  rmsle           -0.1208                 1       5
# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") takes about 30 s on hks
# without a parallel plan (see ?evinf_control); the ascent keeps this fast.
# c.lim narrows its candidates to a range around the profile maximum
# (C_EV = 98), where the ascent finds it.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log + osvAllLagDum,
                  formula_pareto = ~ log1p(troopLag),
                  data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
                  control = evinf_control(c_search = "ascent",
                                        c.lim = c(60, 150), max.diff.par = 0.01))
# glm.nb() does not converge on hks (theta is about 0.04) and warns so: the
# negative binomial competitor cannot fit this tail, which is part of
# what the comparison shows.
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
#>     nb    aic        -1.616e+03                 1       2
#>     nb    bic        -1.535e+03                 1       2
#>     nb   rmse        -3.874e+15                 1       2
#>     nb  rmsle        -2.636e+00                 1       2
#>   zinb    aic        -4.947e+02                 1       2
#>   zinb    bic        -4.448e+02                 1       2
#>   zinb   rmse        -4.586e+01                 1       2
#>   zinb  rmsle        -2.072e+00                 1       2
# }
```
