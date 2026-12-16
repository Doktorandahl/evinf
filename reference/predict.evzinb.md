# Predictions from evzinb object

Predictions from evzinb object

## Usage

``` r
# S3 method for class 'evzinb'
predict(
  object,
  newdata = NULL,
  type = c("harmonic", "explog", "counts", "pareto_alpha", "zi", "evinf", "count_state",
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

  An evzinb object for which to produce predicted values

- newdata:

  Optional new data (tibble) to produce predicted values from

- type:

  Character string, 'harmonic' for the harmonic mean and 'explog' for
  exponentiated expected log, 'counts' for predicted count of the
  negative binomial component, 'pareto_alpha' for the predicted pareto
  alpha value, 'states' for the predicted component states (prior),
  'count_state' for predicted probability of the count state, 'evinf'
  for predicted probability of the pareto state,'zi' for the predicted
  probability of the zero state, 'all' for all predicted values,
  'quantile' for quantile prediction (scalar or vector, see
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
'pareto_alpha','zi','evinf', 'count_state', and 'quantile' (scalar), or
a tibble for type 'states', 'all', 'quantile' (vector), 'distribution'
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
[`compare_models`](compare_models.md), `predict.evzinb` and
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
#> Warning: C_EV equalled the upper candidate endpoint (173) in 2 of 5 bootstrap replicates; consider widening c.lim.
predict(model)
#>   [1]  44.1177424  63.5955843 319.8502885   9.4106247  44.2411268  43.0073595
#>   [7]  66.8586058  79.6771551  37.8041671  25.6029410   3.5166848   0.5396148
#>  [13] 171.9636922  13.2201351  34.5127552  14.4098608  43.6123119  32.4046434
#>  [19]  64.3263420   3.2541079   9.7957823   5.7253126  11.9549118  14.0470693
#>  [25]   0.6742286  67.4261181  13.8139880  20.1156890  10.5838908  25.4762926
#>  [31]  18.1987269  25.0142984  32.1249421  51.5851308   9.3740051  79.8954397
#>  [37]   2.8495855  20.5096541   9.5407568  59.1844513  46.5325372   3.2585050
#>  [43]   8.7763763  16.1422814  17.2430912 134.6599824  81.9081944  45.7452297
#>  [49] 109.9561680   2.5315046  16.9721328  49.2819046  20.4239142  54.2358054
#>  [55]  49.9151533  11.7025872   0.9679053  94.1450730  79.6957401  24.4526090
#>  [61]  21.1194757  58.5282392   2.9010969  59.4880041  52.0676060  25.3327049
#>  [67]   8.9615081  31.3505254  69.2013101  77.4209492   1.8439085  17.5994934
#>  [73]  51.3436343  77.7514382   2.5368606  14.3253641  32.8998498   4.4252419
#>  [79]  11.8964071  42.7827498  34.8948788  15.6834659   7.4606999  14.6010730
#>  [85]   4.5201388  21.2804848   2.7858528 105.6662479   2.8405224  27.3031613
#>  [91]   9.3169359  79.8607242  50.2775854  97.7436632  39.3998144  23.9621430
#>  [97]  70.0322387  11.0757384  20.0581779  94.0492552
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 100 × 10
#>    harmonic explog   q90 pr_zero pr_count pr_evi pr_zc pr_pareto  count
#>       <dbl>  <dbl> <dbl>   <dbl>    <dbl>  <dbl> <dbl>     <dbl>  <dbl>
#>  1    44.1   45.2    196   0.441    0.382 0.177  0.441    0.177   16.7 
#>  2    63.6   63.7    218   0.738    0.227 0.0351 0.738    0.0351 250.  
#>  3   320.   321.    1041   0.524    0.326 0.150  0.524    0.150  883.  
#>  4     9.41   9.49     4   0.666    0.288 0.0455 0.666    0.0455   2.19
#>  5    44.2   44.5    179   0.629    0.313 0.0585 0.629    0.0585 103.  
#>  6    43.0   44.8    196   0.392    0.457 0.151  0.392    0.151   18.3 
#>  7    66.9   68.1    212   0.416    0.336 0.248  0.416    0.248   44.0 
#>  8    79.7   82.7    241   0.332    0.395 0.273  0.332    0.273   44.1 
#>  9    37.8   38.8    188   0.454    0.398 0.148  0.454    0.148   15.3 
#> 10    25.6   25.8     98   0.650    0.272 0.0779 0.650    0.0779  38.2 
#> # ℹ 90 more rows
#> # ℹ 1 more variable: pareto_alpha <dbl>
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 100 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     2   196   350
#>  2     0   218   796
#>  3     0  1041  3137
#>  4     0     4   208
#>  5     0   179   376
#>  6     4   196   441
#>  7    12   212   364
#>  8    24   241   524
#>  9     1   188   344
#> 10     0    98   233
#> # ℹ 90 more rows
predict(model, type='distribution') # the full predictive distribution (H.2)
#> # A tibble: 579,100 × 3
#>     .row     y   prob
#>    <int> <int>  <dbl>
#>  1     1     0 0.465 
#>  2     1     1 0.0213
#>  3     1     2 0.0197
#>  4     1     3 0.0183
#>  5     1     4 0.0171
#>  6     1     5 0.0161
#>  7     1     6 0.0151
#>  8     1     7 0.0142
#>  9     1     8 0.0133
#> 10     1     9 0.0125
#> # ℹ 579,090 more rows
predict(model, type='exceedance', threshold = c(10, 100)) # exceedance probs (H.4)
#> # A tibble: 100 × 2
#>    p_ge_10 p_ge_100
#>      <dbl>    <dbl>
#>  1  0.388    0.179 
#>  2  0.252    0.185 
#>  3  0.472    0.439 
#>  4  0.0525   0.0455
#>  5  0.340    0.177 
#>  6  0.415    0.153 
#>  7  0.513    0.284 
#>  8  0.585    0.316 
#>  9  0.357    0.149 
#> 10  0.285    0.0991
#> # ℹ 90 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 10,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1     0
#>  2     2     1     0
#>  3     3     1  1938
#>  4     4     1     0
#>  5     5     1     0
#>  6     6     1     3
#>  7     7     1   186
#>  8     8     1   233
#>  9     9     1    16
#> 10    10     1     0
#> # ℹ 9,990 more rows
# }
```
