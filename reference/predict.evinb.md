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
  ci_type = c("percentile", "basic", "normal", "bc"),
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

- ci_type:

  The bootstrap interval for \`confint = TRUE\`: \`"percentile"\` (the
  default), \`"basic"\`, \`"normal"\` or \`"bc"\`; see
  \[confint.evzinb()\] for what each assumes. All but the percentile are
  centred on the original fit's prediction (also with \`pred =
  "bootstrap_median"\`).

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
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5,
               boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                      max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
predict(model)
#>    [1]  3.254296  8.261961  3.984564 14.018250 10.146738  4.813136 10.234157
#>    [8] 18.713483  9.904729  4.024980 22.671778  7.282534  7.714412  2.893608
#>   [15] 10.397867  8.353326  6.109452 12.545735 11.103714  6.454925 10.187736
#>   [22]  8.024481  5.207352  2.214771 11.758685 10.042159  6.115185  3.057015
#>   [29]  7.864282 10.110269 20.692798  8.350846  8.071037  8.378906  2.123569
#>   [36]  4.037070  6.800241  4.749865 13.814654 13.353444  4.688577  6.893066
#>   [43] 10.067943  9.168301  2.920005  4.848587  9.559765 13.116124  7.330268
#>   [50] 14.029516  7.019452  3.710937  8.205163  2.151731 11.825480 28.272175
#>   [57]  3.786319  3.352416 10.041673  5.486668 36.949511  7.056806  7.306564
#>   [64]  9.648958  4.740407  9.004909  1.999625 19.066560 10.491427 19.724427
#>   [71] 10.115385  6.205827 12.381684  3.042774  2.084590  7.883176  5.902007
#>   [78] 11.797230  8.159594  3.941840  3.520863  5.246496 16.238214  2.151620
#>   [85]  7.921213 11.318939  9.056887  4.970907  6.326110  6.365476  5.017841
#>   [92] 15.929424 11.788933  8.487139 22.148707 17.477823  3.169209  5.181012
#>   [99]  4.499508  5.936411  5.520403 10.410337  2.632881  6.371188  3.640259
#>  [106] 22.790475 10.219903 11.677007  7.060809 14.061229  3.748363  3.790695
#>  [113] 12.515484  5.212853  6.463812  6.027212  7.824388  5.102254 11.501931
#>  [120]  6.959658  6.220434 20.184541  5.566145  5.505037  4.449900 10.768273
#>  [127]  5.513976  9.251177  4.187128  7.417021  7.417023  4.693616  8.935312
#>  [134]  4.300448  9.857067  1.859323  5.847282  6.463454  4.809124  9.015586
#>  [141]  2.342436 16.230979  2.724658  5.476547  2.515891  5.701791 22.511000
#>  [148]  6.005279  2.263110  2.337622 15.582585  8.449367  4.102966  4.018544
#>  [155]  3.489189  5.392134 15.138669  5.823956  3.592835 28.282777  8.126282
#>  [162]  6.500428 10.343802 14.768856 11.433379 25.985172  4.268859  3.732448
#>  [169]  9.433974 10.166602 23.197740  6.460368  6.815425  4.404175  3.959422
#>  [176]  4.632983  9.423324 25.596833 12.258333 17.772966  2.041654 15.265932
#>  [183] 10.026613  3.756219  6.849329  4.026221 12.627736  3.677873  3.401521
#>  [190]  3.706698  4.292740 11.416073  6.366798  7.896401  3.988343  3.140316
#>  [197] 19.931274  4.812950  9.803649  7.339613  9.610373 12.538257 20.579965
#>  [204] 10.254857  1.862216 21.503642 12.951500 12.017912  7.587310  9.873633
#>  [211]  6.919288  9.412849  6.364009  3.812012  8.651856 18.634508  3.900050
#>  [218]  2.773511  7.369353  5.169655  2.193676  4.545382  5.547198  6.839206
#>  [225]  3.816302 15.452205  7.654043  2.154956  4.941802  9.940384  3.250300
#>  [232]  1.282479  5.339561  8.584822  6.572081  7.109518  7.652939  2.522935
#>  [239] 17.026126 11.260127  8.421944  8.333021  8.432462  5.783372 21.380896
#>  [246]  2.619474  5.138576  7.314959  7.851511 13.001762  9.017486  9.541255
#>  [253]  4.227094  4.035720 14.743277 18.146044  1.197502  7.861607 10.150775
#>  [260]  5.576392 10.564248  7.694580  5.574072 15.827624 16.625328  6.546920
#>  [267]  3.920387  3.006562  7.868889  3.942334  4.143426  6.397129  2.680982
#>  [274] 46.587250  4.916433 14.495832  1.349857  7.966538  2.503473  9.838710
#>  [281]  9.588403  3.899336 10.010371  4.475890  5.713594  4.595523  5.403776
#>  [288]  8.522591  9.374162 14.626521  3.772096 10.584028  9.119622  1.981012
#>  [295] 19.120094  6.080652  9.878107 14.131150  5.782492  4.207198  9.061138
#>  [302]  2.462863 31.921223  8.154460 12.565906 20.173582 10.252336 14.167080
#>  [309]  4.881249  6.206680 11.363610  7.701351  4.068181  3.630462  5.453893
#>  [316] 11.089930  4.277779  4.432205  3.394175 10.018275 12.897941 18.793058
#>  [323]  9.161644  2.449423  7.060878  8.167705  5.912456 10.627890  6.924218
#>  [330] 14.555613  5.060092  3.701299  6.918819 13.918151  4.887136  8.238174
#>  [337] 18.138141  5.003775  6.739945  6.074182 19.260334  4.564332  7.095827
#>  [344]  4.136688  1.159165  3.022413 17.633743  5.731448  9.143762 31.021477
#>  [351] 27.227185 11.508564  6.915056  4.519478 26.646747 12.685240  5.029853
#>  [358]  5.893047  1.701647  5.739840  1.496249 15.523015  7.343329  7.416796
#>  [365]  4.100747  8.993623 10.234861 15.136685  6.017768  3.864640  6.361617
#>  [372]  6.886823  2.978018  4.808602  3.573870  5.325838  5.190991  5.156720
#>  [379]  4.422671 24.639984 14.848202 20.253840  5.340816  7.011091 10.283986
#>  [386]  8.144533  1.789249  8.038879  2.159884  3.564646 23.133715 13.020680
#>  [393] 16.041637  9.141480  7.918243  3.133804 26.033449  7.808760  5.310506
#>  [400]  8.474469 13.703254 16.784408  6.030614  7.462680  4.803789  7.741480
#>  [407]  4.208072  9.079502 18.425772  4.142500  5.805726 12.266744 11.856856
#>  [414]  4.764584  4.359007 11.727514 10.142636  4.120049  1.951851 13.270976
#>  [421] 11.620092  3.440067  4.324397  1.480942 10.289539 15.111760  2.601007
#>  [428]  5.037040  6.167778  3.530969  1.858004 10.209367  1.689784  7.357229
#>  [435]  7.180506  4.904250  7.700423  8.333676  4.818937 10.601040  6.263721
#>  [442] 32.619602  5.815285 13.272011  8.056536  1.764497  3.206037  8.077100
#>  [449]  9.377972  2.097430 11.082906  5.715441  3.505805  2.102818  3.360668
#>  [456]  6.312016  7.268660  1.283498  4.124866  6.443131  6.603530 27.718101
#>  [463] 10.957554  9.052969  6.464361  8.343668  4.259734  7.166544 21.275822
#>  [470] 19.451075  4.686829  3.886698 11.298047  8.486664 11.059969  4.106081
#>  [477]  5.698644  6.581458 20.159059  5.735633  4.986660  4.445775  6.033255
#>  [484]  4.411536 29.886247 32.299901  4.497904  2.908225  2.899076 10.823412
#>  [491]  4.035163 34.321849  5.162347  5.144729 39.000401  4.158545  7.145842
#>  [498]  3.538845  8.649424  3.932318  7.923762  5.529317  2.383438  6.654066
#>  [505]  9.366506 22.434524  2.124963  4.025342 11.341343  2.583236  1.901762
#>  [512]  4.902711  3.976969  8.379291  6.540705  6.643387  6.638070  6.137125
#>  [519]  6.835901  9.370874  7.670606  9.540357  2.549924 11.523211  9.249520
#>  [526]  2.201306  7.560296 11.734458 13.621771  7.652728  3.946384 15.001522
#>  [533] 16.249915  5.558071 12.728773  5.631405  6.923995 15.336228 12.031017
#>  [540]  4.002986  3.953819 10.649300  7.944515  7.406792 18.785651  5.362735
#>  [547]  3.493336  8.362596  1.977548  6.570771  7.932159  4.816592  2.364541
#>  [554]  4.170703 12.672038  3.293393  1.623374  8.926129  7.275738  6.570909
#>  [561]  3.826376  8.593373 13.170492  3.530303  6.553183 23.273408  5.975856
#>  [568]  7.160658  3.286789 15.182979  3.015049 14.312045 13.056076  5.894767
#>  [575] 16.281962 16.564669 10.315159 17.384172  1.818943  2.601459  4.625892
#>  [582]  8.140490 20.804694 18.085928  6.790089 12.566668 10.533194 10.344537
#>  [589]  6.627508  5.265974  7.723312  5.998171 19.020846  3.825495  2.210651
#>  [596] 10.657985  4.256836  7.902032 24.492773  3.506449  4.289949 20.663431
#>  [603] 13.327545 11.149182  5.274666  3.693358  2.157924  6.684032 26.241418
#>  [610]  5.979264  8.437294 15.962937  6.166715  4.565728 25.365811  3.619685
#>  [617]  5.027031  2.258056  7.275868  3.942108  7.049869  1.866047 26.587107
#>  [624] 26.181817 13.020315  5.749789 11.312440  7.568994 10.073148 19.126943
#>  [631]  4.087768  5.935000  2.819558  6.937887  4.123845  3.391692  7.496589
#>  [638] 11.454211  4.446592 14.175460  1.112858  4.311576  8.410572  3.342571
#>  [645]  4.747293  2.490550  8.652369  3.236661  3.608235  4.445896  5.800285
#>  [652]  3.713330 25.839658  4.253180  9.696716  1.271429  9.077743 13.032709
#>  [659]  4.102800  7.847575  9.810023 15.647016  5.448681  2.975304  3.685487
#>  [666]  6.140716  4.833847  8.926410  5.193364 18.527234  3.097286  9.602383
#>  [673]  7.384968  2.563063 13.354037  2.295623  4.299313  3.031029  5.410020
#>  [680]  4.002515 16.310433  3.471370  8.978005  5.323180  2.848165  6.173917
#>  [687]  5.914374 10.828048 12.438109  4.344731 18.158773  9.371486  2.768639
#>  [694]  2.764191 11.397884  6.793721  2.967842 16.965720 10.923655  7.988509
#>  [701]  4.563547 18.977557 12.489628  6.873664  3.530038  3.988680  2.201230
#>  [708]  4.402672 24.995927 21.004998 18.391648 13.649859  4.280183  2.125217
#>  [715]  7.772043  1.548765  6.987299 18.699890 10.241730 17.251985  9.651698
#>  [722]  4.706243 13.196487  7.730534  4.897149 11.835402  1.808718 13.012153
#>  [729]  7.568663  5.867956  5.356905 10.537292  3.777573  4.046282  9.966182
#>  [736]  6.862364 11.997262  8.603908 17.300790  9.982056  1.160141  3.244183
#>  [743] 11.752671  7.578951  4.276980  3.674965 18.107216  4.402702 17.256466
#>  [750] 16.794855  3.295692  4.964095  4.070985 13.427619  2.323282  2.042694
#>  [757] 34.959003 17.105444 22.213063  3.230747  5.516901 11.114060  2.880414
#>  [764]  7.528302  5.420018 15.880218 11.202203 16.743374  8.269650  4.036237
#>  [771] 11.181743  3.155911 16.059195 11.618629  7.739015  5.052904 10.955357
#>  [778]  8.890208  7.837455 18.449245  6.545112 22.091383  5.426114  7.057832
#>  [785] 19.046666  2.312546  7.933817  4.953321  8.173143  5.464527 11.440255
#>  [792] 17.211712 15.373327 11.959401  7.720024  3.658111  7.338819  2.169701
#>  [799]  0.991274 19.219797  2.589366  1.693686 15.673011  4.591262  6.040147
#>  [806]  6.240106  7.932069 13.308912 14.153318  1.865405 10.503447  8.794606
#>  [813] 12.755638  1.662172  7.208272 15.411326 13.403339  2.853267  3.040636
#>  [820] 12.060161  4.844136 13.386919  5.933710  5.103607  5.096499  5.822868
#>  [827]  2.531743 27.485816  3.549979  9.803755  6.957769 27.339596 19.912066
#>  [834]  5.064349  6.974870 14.933124 24.582785 10.710081  2.799260  3.437125
#>  [841] 21.535570  2.050311 39.811508  6.410467  3.702048  5.332658 13.682656
#>  [848]  9.336817  2.095570  6.438611  7.759945 10.264206  2.671118  1.175059
#>  [855]  7.350196  4.139973  4.245337  3.506017  7.171424  4.188744  9.325063
#>  [862] 15.955158  2.917112 10.398596  6.992544 17.520592  7.145461  2.100793
#>  [869] 10.309327  5.334977 25.886510  7.342963  5.016889  6.576936  3.950611
#>  [876] 10.232243 11.254515 19.588811 10.801078  5.622605  3.512991 13.634175
#>  [883]  6.603908 13.503700 16.048288 14.492899  5.029832 19.532641  4.424982
#>  [890]  6.471967 11.696478  6.754097 13.507862  6.481439 12.279492  7.709316
#>  [897]  4.774442 10.329314  2.941498  3.629096  2.479596  9.074497  8.657819
#>  [904]  2.777400  8.116601  7.692157 15.403844  8.837442 16.586822  4.778592
#>  [911]  5.620464  4.480039  2.746413  8.087794 15.449219  8.096633  8.633356
#>  [918]  8.568667  6.786282 18.171457 11.852043 32.643288 10.173633  3.491143
#>  [925] 11.012159  4.547597  4.684204  7.415679 16.696105  8.594066 12.248054
#>  [932]  9.676303  4.394951  2.299114 14.752541 19.687007  7.762061  1.852810
#>  [939]  3.924810  2.716660  6.045628  7.933992 10.130188  9.150725  4.029968
#>  [946]  9.657624 24.503821 31.315030  5.811243  7.330848 19.101591  5.396138
#>  [953] 15.499166  9.865773  7.354287  6.168103 12.690805  6.447743  5.359809
#>  [960]  1.776286  5.403148  7.876190  1.930849 18.373143  3.803684  2.401522
#>  [967] 28.592608  1.252230 14.201866  5.809359 11.098626 10.504772  4.331410
#>  [974]  5.466654  1.530835  3.722234  5.570135 13.326231 25.804496  5.986147
#>  [981] 13.161992 11.183165  5.601149 11.354619  9.791186  8.321293  3.555591
#>  [988]  6.808585 12.461213 10.748480  3.847802  4.984360  7.077409 11.152485
#>  [995]  8.083555  4.610635  2.816659  5.012499  1.958143  3.867175
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 8
#>    harmonic explog   q90 pr_count pr_evi pr_pareto count pareto_alpha
#>       <dbl>  <dbl> <dbl>    <dbl>  <dbl>     <dbl> <dbl>        <dbl>
#>  1     3.25   3.28     4    0.970 0.0302    0.0302  1.52        5.71 
#>  2     8.26   8.45    13    0.913 0.0872    0.0872  2.94        3.58 
#>  3     3.98   4.07     7    0.980 0.0196    0.0196  2.67        2.56 
#>  4    14.0   14.7     53    0.884 0.116     0.116   6.37        2.27 
#>  5    10.1   10.6     17    0.917 0.0834    0.0834  4.47        2.22 
#>  6     4.81   4.97     9    0.982 0.0177    0.0177  3.51        1.82 
#>  7    10.2   10.6     50    0.898 0.102     0.102   3.79        2.93 
#>  8    18.7   22.9     39    0.917 0.0833    0.0833 10.6         0.868
#>  9     9.90  10.5     17    0.951 0.0490    0.0490  6.18        1.56 
#> 10     4.02   4.06     6    0.963 0.0369    0.0369  1.88        4.99 
#> # ℹ 990 more rows
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 1,000 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     1     4    60
#>  2     2    13    91
#>  3     2     7    65
#>  4     6    53   147
#>  5     4    17   129
#>  6     3     9    68
#>  7     3    50   110
#>  8     9    39   575
#>  9     5    17   138
#> 10     1     6    64
#> # ℹ 990 more rows
# The full predictive distribution (H.2). The tail is heavy, so the default
# support reaches max_support for some rows: give a few rows and a support.
predict(model, newdata = sim_evinb[1:3, ], type='distribution', support = 0:500)
#> # A tibble: 1,503 × 3
#>     .row     y    prob
#>    <int> <int>   <dbl>
#>  1     1     0 0.350  
#>  2     1     1 0.250  
#>  3     1     2 0.156  
#>  4     1     3 0.0924 
#>  5     1     4 0.0533 
#>  6     1     5 0.0302 
#>  7     1     6 0.0170 
#>  8     1     7 0.00945
#>  9     1     8 0.00523
#> 10     1     9 0.00288
#> # ℹ 1,493 more rows
predict(model, type='exceedance', threshold = c(10, 100)) # exceedance probs (H.4)
#> # A tibble: 1,000 × 2
#>    p_ge_10 p_ge_100
#>      <dbl>    <dbl>
#>  1  0.0337 0.000579
#>  2  0.125  0.00730 
#>  3  0.0501 0.00333 
#>  4  0.319  0.0242  
#>  5  0.194  0.0179  
#>  6  0.0843 0.00500 
#>  7  0.176  0.0134  
#>  8  0.479  0.0457  
#>  9  0.257  0.0167  
#> 10  0.0454 0.00117 
#> # ℹ 990 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 100,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1     0
#>  2     2     1     1
#>  3     3     1     0
#>  4     4     1    59
#>  5     5     1     9
#>  6     6     1     2
#>  7     7     1     0
#>  8     8     1    60
#>  9     9     1    11
#> 10    10     1     0
#> # ℹ 99,990 more rows
# }
```
