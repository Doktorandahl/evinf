# Predictions from evinb object

Predictions from evinb object

## Usage

``` r
# S3 method for class 'evinb'
predict(
  object,
  newdata = NULL,
  type = c("harmonic", "explog", "counts", "pareto_alpha", "evinf", "count_state",
    "states", "all", "quantile", "distribution", "exceedance", "draws"),
  pred = c("original", "bootstrap_median", "bootstrap_mean"),
  quantile = NULL,
  confint = FALSE,
  conf_level = 0.95,
  multicore = NULL,
  ncores = NULL,
  return_bootstraps = FALSE,
  exclude_degenerate = TRUE,
  support = NULL,
  max_support = 1e+05,
  format = c("long", "matrix"),
  threshold = NULL,
  n_draws = 1000,
  parameter_uncertainty = FALSE,
  seed = NULL,
  keep = NULL,
  clamp_alpha_pl = FALSE,
  ...
)
```

## Arguments

- object:

  An evinb object for which to produce predicted values

- newdata:

  Optional new data (tibble) to produce predicted values from

- type:

  Character string, 'harmonic' for the harmonic mean and 'explog' for
  exponentiated expected log, 'counts' for predicted count of the
  negative binomial component, 'pareto_alpha' for the predicted pareto
  alpha value, 'states' for the predicted component states (prior),
  'count_state' for predicted probability of the count state, 'evinf'
  for predicted probability of the pareto state, 'all' for all predicted
  values, 'quantile' for quantile prediction (scalar or vector, see
  \`quantile\`), 'distribution' for the full predictive distribution,
  'exceedance' for exceedance probabilities (see \`threshold\`), and
  'draws' for predictive draws (see \`n_draws\`).

- pred:

  Type of prediction to be used, defaults to the original prediction
  from the fitted model, with alternatives being the bootstrapped median
  or mean. Note that bootstrap mean may yield infinite values,
  especially when doing quantile prediction

- quantile:

  Quantile(s) for which to produce quantile prediction. A single value
  keeps the existing scalar behavior exactly (a vector, e.g. \`c(.5, .9,
  .99)\` (round10 H.3), returns a tibble with one \`qXX\` column per
  probability (\`qXX_lo\`/\`qXX_hi\` too, with \`confint = TRUE\`)).

- confint:

  Should confidence intervals be made for the predictions? Note: only
  available for vector type predictions and not 'states', 'all' or
  'distribution'.

- conf_level:

  What confidence level should be used for confidence intervals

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

- return_bootstraps:

  Should the bootstrapped predictions be returned as well? Useful for
  further custom analyses of the bootstrapped predictions.

- exclude_degenerate:

  Drop bootstrap replicates flagged degenerate (default TRUE); see the
  alpha_floor argument of evinf_control().

- support:

  (round10 H.2) \`type = 'distribution'\` only: shared support (vector
  of \`y\` values) for every row. \`NULL\` (default) uses \`0:K\`, \`K\`
  the ceiling of the 0.999 mixture quantile of the heaviest-tailed row,
  capped at \`max_support\`.

- max_support:

  (round10 H.2) Upper bound on the default \`support\`'s \`K\` (default
  1e5); ignored when \`support\` is given explicitly.

- format:

  (round10 H.2) \`type = 'distribution'\` only: \`'long'\` (default; a
  tibble with \`.row\`, \`y\`, \`prob\`) or \`'matrix'\` (the raw n x K
  matrix; \`keep\` is ignored).

- threshold:

  (round10 H.4) \`type = 'exceedance'\` only: a vector of thresholds;
  result columns are \`p_ge\_\<threshold\>\`, \`P(Y \>= threshold)\`.

- n_draws:

  (round10 H.5) \`type = 'draws'\` only: number of predictive draws per
  row.

- parameter_uncertainty:

  (round10 H.5) \`type = 'draws'\` only: if \`TRUE\`, each draw uses a
  randomly chosen usable bootstrap replicate's parameters instead of the
  full-sample estimate.

- seed:

  (round10 H.5) \`type = 'draws'\` only: optional seed; the caller's
  \`.Random.seed\` is left untouched either way (same convention as
  \`simulate()\`).

- keep:

  (round10 H.6) Optional character vector of \`newdata\` column names to
  carry into the result (a join key for panel data); supported for
  \`type\` in \`'quantile'\` (vector), \`'distribution'\` (\`format =
  'long'\`), \`'exceedance'\` and \`'draws'\`.

- clamp_alpha_pl:

  (round11 A4) \`type = 'explog'\` (and \`'all'\`) only: \`FALSE\`
  (default) uses the fitted \`alpha_pl\` as-is and warns below 0.1;
  \`TRUE\` clamps at 0.1; a positive number clamps there instead. Exempt
  from the global \`alpha_pl_floor\` (which stays in force for
  \`'harmonic'\`/\`'quantile'\`). The clamp used is recorded as a
  \`"clamp_alpha_pl"\` attribute on the result.

- ...:

  Not used; any name here is an unknown argument and errors (round11
  A5), naming the valid arguments for the requested \`type\`. A known
  argument supplied for a \`type\` it does nothing for (e.g.
  \`threshold\` with \`type = "harmonic"\`) warns instead, since it has
  a named formal below and never reaches here.

## Value

A vector of predicted values for type 'harmonic', 'explog', 'counts',
'pareto_alpha','evinf', 'count_state', and 'quantile' (scalar), or a
tibble for type 'states', 'all', 'quantile' (vector), 'distribution'
(\`format = 'long'\`), 'exceedance', 'draws', or if confint=T; a matrix
for 'distribution' with \`format = 'matrix'\`.

## Details

The likelihood, CDF, quantile prediction, residuals and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) all use the
discretised Pareto distribution (the integer-valued distribution the
model is actually fit on). The `'harmonic'` and `'explog'` point
predictions instead use the harmonic and geometric means of the
\*continuous\* Pareto distribution as a closed-form approximation to the
corresponding discretised-Pareto moments; this keeps existing point
predictions unchanged but means they are not computed from exactly the
same distribution as the rest of the model.

`type = 'explog'` is \\C \cdot \exp(1/\alpha\_{PL})\\, which grows
explosively as the fitted Pareto shape \\\alpha\_{PL}\\ approaches 0.
Unlike `'harmonic'` and `'quantile'`, this path is exempt from the
global `evinf_control(alpha_pl_floor = )`; `clamp_alpha_pl` is its own,
separate knob (round11 A4). With `clamp_alpha_pl = FALSE` (the default),
the fitted \\\alpha\_{PL}\\ is used as-is and a warning fires whenever
any value is below 0.1, since the prediction is effectively undefined
there (\\e^{10} \approx 2.2 \times 10^4\\, and it may be `Inf`); check
`glance()$min_alpha_pl`, and either pass `clamp_alpha_pl = TRUE` (clamps
at 0.1) or a positive number (clamps there instead), or use
`type = 'harmonic'`. The clamp actually applied (`FALSE`, or the numeric
floor) is recorded as a `"clamp_alpha_pl"` attribute on the result.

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
model <- evinb(y~x1+x2+x3,data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 1 of 5 bootstrap replicates; consider widening c.lim.
predict(model)
#>   [1]  42.3822117  73.6517062 517.2288503   8.9195177  51.6865470  44.1291704
#>   [7]  75.0013671  89.1515602  36.7821476  30.4214887   4.2247224   0.8138433
#>  [13] 293.7043441  13.6451104  31.8598653  13.7128753  33.2290718  36.3690783
#>  [19]  56.6380823   3.7977696  10.7950818   6.5849612  12.6695785  14.8820547
#>  [25]   1.0461611  62.3573242  13.7080611  18.6017309  11.3412636  28.4839096
#>  [31]  19.8804625  27.9566198  39.8342406  53.3460237   9.7611763  67.1841841
#>  [37]   3.5736832  20.6783160   9.6815151  56.4590710  33.5044825   3.7424690
#>  [43]   9.8038412  16.4196177  18.4039265 191.5570935  98.9052741  50.3053601
#>  [49] 112.2839566   2.9761519  19.9771137  56.9433173  20.9653814  54.0789710
#>  [55]  37.3284389  11.2229002   1.3912753 128.3032822  81.4338235  26.1812964
#>  [61]  22.9575919  72.5897167   3.3924067  46.4391311  55.0009975  27.9374945
#>  [67]   9.1249877  36.1602545  81.1722356  99.9826780   2.1881827  20.3740696
#>  [73]  53.1492374 111.9303183   2.9987537  13.4005210  34.9661611   5.3132288
#>  [79]  11.9648137  38.5238146  36.4736390  16.8555654   7.9384397  15.7734749
#>  [85]   5.6103380  23.7496267   3.3338974 152.8632730   2.7947769  26.4982812
#>  [91]  10.2771712 104.5622526  42.9756982 125.1737643  47.1210468  26.5591184
#>  [97]  65.0855640  11.8043456  17.5769320  81.3988816
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 100 × 8
#>    harmonic explog   q90 pr_count pr_evi pr_pareto   count pareto_alpha
#>       <dbl>  <dbl> <dbl>    <dbl>  <dbl>     <dbl>   <dbl>        <dbl>
#>  1    42.4   42.8    186    0.845 0.155     0.155   13.9           6.01
#>  2    73.7   73.9    214    0.956 0.0437    0.0437  67.4           4.16
#>  3   517.   518.    1159    0.844 0.156     0.156  573.            3.87
#>  4     8.92   8.99     4    0.957 0.0425    0.0425   0.772         7.56
#>  5    51.7   52.2    191    0.938 0.0619    0.0619  40.5           3.32
#>  6    44.1   45.6    198    0.865 0.135     0.135   15.5           2.92
#>  7    75.0   75.3    202    0.781 0.219     0.219   42.6           8.34
#>  8    89.2   90.1    234    0.757 0.243     0.243   52.0           4.86
#>  9    36.8   37.3    183    0.870 0.130     0.130   11.6           4.83
#> 10    30.4   30.5    170    0.921 0.0788    0.0788  16.6           7.72
#> # ℹ 90 more rows
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 100 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     0   186   294
#>  2     0   214  1068
#>  3    16  1159  8554
#>  4     0     4   205
#>  5     0   191   657
#>  6     0   198   443
#>  7     3   202   613
#>  8     4   234   744
#>  9     0   183   305
#> 10     0   170   280
#> # ℹ 90 more rows
predict(model, type='distribution') # the full predictive distribution (H.2)
#> # A tibble: 1,891,000 × 3
#>     .row     y    prob
#>    <int> <int>   <dbl>
#>  1     1     0 0.522  
#>  2     1     1 0.0502 
#>  3     1     2 0.0274 
#>  4     1     3 0.0190 
#>  5     1     4 0.0146 
#>  6     1     5 0.0119 
#>  7     1     6 0.0100 
#>  8     1     7 0.00867
#>  9     1     8 0.00764
#> 10     1     9 0.00682
#> # ℹ 1,890,990 more rows
predict(model, type='exceedance', threshold = c(10, 100)) # exceedance probs (H.4)
#> # A tibble: 100 × 2
#>    p_ge_10 p_ge_100
#>      <dbl>    <dbl>
#>  1  0.321    0.188 
#>  2  0.338    0.179 
#>  3  0.525    0.404 
#>  4  0.0607   0.0425
#>  5  0.319    0.160 
#>  6  0.312    0.173 
#>  7  0.436    0.304 
#>  8  0.463    0.335 
#>  9  0.290    0.157 
#> 10  0.273    0.123 
#> # ℹ 90 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 10,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1   177
#>  2     2     1   107
#>  3     3     1     2
#>  4     4     1     0
#>  5     5     1     0
#>  6     6     1     1
#>  7     7     1     0
#>  8     8     1     0
#>  9     9     1     3
#> 10    10     1     0
#> # ℹ 9,990 more rows
# }
```
