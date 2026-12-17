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
# optimum but takes a second or two here; the ascent keeps this example fast.
model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5,
               boot_seed = 1, control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
predict(model)
#>    [1]  3.2542463  8.2625763  3.9848308 14.0158007 10.1483281  4.8136246
#>    [7] 10.2349771 18.7203887  9.9049461  4.0248699 22.6748816  7.2823577
#>   [13]  7.7169914  2.8943684 10.3966085  8.3549573  6.1095841 12.5457053
#>   [19] 11.1036273  6.4542136 10.1870737  8.0236702  5.2071235  2.2150894
#>   [25] 11.7600716 10.0452133  6.1154934  3.0574569  7.8667073 10.1113690
#>   [31] 20.6959275  8.3526708  8.0710951  8.3805900  2.1236100  4.0370560
#>   [37]  6.8016610  4.7496846 13.8142630 13.3552973  4.6884953  6.8941724
#>   [43] 10.0678925  9.1683279  2.9199172  4.8491952  9.5606575 13.1177302
#>   [49]  7.3312802 14.0311108  7.0191893  3.7109901  8.2053550  2.1516875
#>   [55] 11.8234139 28.2733906  3.7862051  3.3526233 10.0417795  5.4867687
#>   [61] 36.9456772  7.0572869  7.3058117  9.6514022  4.7408280  9.0056498
#>   [67]  1.9997477 19.0662437 10.4940991 19.7192097 10.1161660  6.2074567
#>   [73] 12.3836780  3.0428513  2.0845796  7.8833616  5.9025465 11.8015540
#>   [79]  8.1606075  3.9419368  3.5208385  5.2465294 16.2392496  2.1517096
#>   [85]  7.9207952 11.3215241  9.0555937  4.9710423  6.3257230  6.3652649
#>   [91]  5.0181597 15.9299182 11.7878672  8.4866243 22.1504212 17.4847176
#>   [97]  3.1694855  5.1815779  4.5006421  5.9373474  5.5213539 10.4133633
#>  [103]  2.6328487  6.3711488  3.6403226 22.7904162 10.2198455 11.6768128
#>  [109]  7.0605819 14.0583951  3.7484418  3.7906574 12.5135065  5.2136291
#>  [115]  6.4642875  6.0280081  7.8264198  5.1024013 11.5038371  6.9602553
#>  [121]  6.2216712 20.1873871  5.5663579  5.5051928  4.4496937 10.7684044
#>  [127]  5.5140113  9.2523663  4.1873546  7.4187446  7.4174064  4.6939174
#>  [133]  8.9353265  4.3016898  9.8585172  1.8593526  5.8476695  6.4649262
#>  [139]  4.8095648  9.0178025  2.3427841 16.2320231  2.7249133  5.4770689
#>  [145]  2.5159252  5.7031255 22.5068536  6.0053361  2.2631515  2.3377833
#>  [151] 15.5883415  8.4509846  4.1028854  4.0188713  3.4899217  5.3936982
#>  [157] 15.1403017  5.8251398  3.5935427 28.2857816  8.1262807  6.5011551
#>  [163] 10.3427426 14.7710659 11.4387357 25.9806408  4.2687617  3.7332792
#>  [169]  9.4368042 10.1687725 23.1916798  6.4604324  6.8150038  4.4039351
#>  [175]  3.9593205  4.6327487  9.4228334 25.5946556 12.2579020 17.7750613
#>  [181]  2.0416258 15.2678095 10.0286100  3.7570990  6.8487991  4.0259803
#>  [187] 12.6256472  3.6780175  3.4013687  3.7069396  4.2925740 11.4183995
#>  [193]  6.3685799  7.8954669  3.9887841  3.1404716 19.9328144  4.8140544
#>  [199]  9.8042198  7.3414200  9.6108832 12.5354809 20.5793687 10.2588194
#>  [205]  1.8624866 21.4962123 12.9536419 12.0200014  7.5881761  9.8739721
#>  [211]  6.9198563  9.4132884  6.3650996  3.8128451  8.6506876 18.6341109
#>  [217]  3.8999133  2.7736602  7.3687036  5.1695634  2.1938261  4.5450905
#>  [223]  5.5481897  6.8405187  3.8169022 15.4489178  7.6559706  2.1550684
#>  [229]  4.9413809  9.9421124  3.2504545  1.2826543  5.3404144  8.5846402
#>  [235]  6.5724092  7.1102859  7.6525221  2.5229997 17.0285975 11.2640232
#>  [241]  8.4213959  8.3317790  8.4329481  5.7849615 21.3867365  2.6200221
#>  [247]  5.1390247  7.3164145  7.8531308 13.0015950  9.0189818  9.5418964
#>  [253]  4.2268122  4.0355607 14.7468266 18.1490623  1.1975544  7.8612194
#>  [259] 10.1521407  5.5768173 10.5635866  7.6966802  5.5743608 15.8310030
#>  [265] 16.6226808  6.5467525  3.9203495  3.0067435  7.8709839  3.9426670
#>  [271]  4.1433017  6.3967175  2.6809308 46.5890174  4.9160475 14.4957873
#>  [277]  1.3499244  7.9658062  2.5035800  9.8379537  9.5889310  3.8992822
#>  [283] 10.0085843  4.4761261  5.7146078  4.5964578  5.4047371  8.5215002
#>  [289]  9.3744820 14.6276603  3.7719973 10.5857636  9.1207264  1.9810367
#>  [295] 19.1174051  6.0805667  9.8778082 14.1322586  5.7825746  4.2071329
#>  [301]  9.0602712  2.4628560 31.9257110  8.1569023 12.5631818 20.1745219
#>  [307] 10.2550811 14.1709155  4.8824113  6.2063403 11.3628571  7.7018337
#>  [313]  4.0682071  3.6305240  5.4538654 11.0890149  4.2778845  4.4320162
#>  [319]  3.3944921 10.0188533 12.8965585 18.7930332  9.1610114  2.4496558
#>  [325]  7.0604699  8.1676517  5.9130339 10.6306075  6.9265816 14.5591015
#>  [331]  5.0602748  3.7022189  6.9202640 13.9167714  4.8872773  8.2375206
#>  [337] 18.1429238  5.0035832  6.7412086  6.0753601 19.2677467  4.5653278
#>  [343]  7.0958536  4.1365902  1.1591935  3.0227611 17.6383100  5.7316827
#>  [349]  9.1431558 31.0266205 27.2350354 11.5093560  6.9147983  4.5193825
#>  [355] 26.6526257 12.6875899  5.0312792  5.8932890  1.7017285  5.7400815
#>  [361]  1.4963722 15.5223567  7.3456602  7.4187764  4.1005313  8.9934627
#>  [367] 10.2349149 15.1413857  6.0189971  3.8654997  6.3626753  6.8867354
#>  [373]  2.9780210  4.8084468  3.5743082  5.3257429  5.1906906  5.1567407
#>  [379]  4.4225225 24.6414660 14.8513897 20.2591244  5.3421596  7.0112275
#>  [385] 10.2826140  8.1460320  1.7893813  8.0390118  2.1601091  3.5647882
#>  [391] 23.1394855 13.0232070 16.0432826  9.1422953  7.9197378  3.1338981
#>  [397] 26.0385470  7.8095861  5.3114893  8.4735542 13.7029871 16.7807423
#>  [403]  6.0319152  7.4646056  4.8039816  7.7435851  4.2080607  9.0824572
#>  [409] 18.4253768  4.1427247  5.8063173 12.2683733 11.8559417  4.7652614
#>  [415]  4.3591534 11.7294508 10.1416580  4.1199127  1.9518705 13.2680350
#>  [421] 11.6180029  3.4401163  4.3241287  1.4809469 10.2898994 15.1094145
#>  [427]  2.6012274  5.0379390  6.1692564  3.5310229  1.8581362 10.2100840
#>  [433]  1.6897756  7.3579353  7.1799141  4.9042600  7.6993735  8.3352231
#>  [439]  4.8193748 10.6011825  6.2648185 32.6224030  5.8153352 13.2731471
#>  [445]  8.0569312  1.7648835  3.2064674  8.0783251  9.3793367  2.0978403
#>  [451] 11.0823556  5.7165070  3.5058975  2.1029060  3.3612918  6.3121079
#>  [457]  7.2682509  1.2835269  4.1254688  6.4424997  6.6049398 27.7160066
#>  [463] 10.9560054  9.0528673  6.4645694  8.3438370  4.2599965  7.1658825
#>  [469] 21.2780767 19.4558755  4.6872775  3.8877570 11.3022952  8.4867404
#>  [475] 11.0580980  4.1070529  5.6981384  6.5813593 20.1634461  5.7356739
#>  [481]  4.9868508  4.4467912  6.0343733  4.4115733 29.8826543 32.2961284
#>  [487]  4.4977772  2.9083214  2.8997604 10.8246034  4.0358292 34.3224427
#>  [493]  5.1635119  5.1444410 38.9754142  4.1593216  7.1457774  3.5391510
#>  [499]  8.6497450  3.9325916  7.9245540  5.5296048  2.3834692  6.6543233
#>  [505]  9.3654390 22.4363934  2.1250026  4.0251821 11.3401709  2.5832856
#>  [511]  1.9019558  4.9037675  3.9773035  8.3806026  6.5419450  6.6433084
#>  [517]  6.6394328  6.1366890  6.8372772  9.3693382  7.6733323  9.5416081
#>  [523]  2.5498597 11.5265336  9.2518978  2.2014466  7.5616086 11.7333038
#>  [529] 13.6244129  7.6529190  3.9471195 15.0015698 16.2578147  5.5586317
#>  [535] 12.7260631  5.6327202  6.9238747 15.3355213 12.0327537  4.0028718
#>  [541]  3.9537876 10.6511991  7.9442767  7.4072753 18.7861313  5.3627197
#>  [547]  3.4933926  8.3624250  1.9778441  6.5704045  7.9319517  4.8166060
#>  [553]  2.3645409  4.1707072 12.6696293  3.2934264  1.6235295  8.9254443
#>  [559]  7.2777667  6.5724250  3.8270575  8.5951246 13.1726036  3.5302942
#>  [565]  6.5548807 23.2817239  5.9760902  7.1616891  3.2867463 15.1854494
#>  [571]  3.0151489 14.3129963 13.0573655  5.8956552 16.2858198 16.5676823
#>  [577] 10.3155062 17.3798101  1.8190559  2.6015333  4.6272349  8.1410672
#>  [583] 20.8041921 18.0838987  6.7896051 12.5669745 10.5369162 10.3455631
#>  [589]  6.6271830  5.2670090  7.7251951  5.9984195 19.0221259  3.8259192
#>  [595]  2.2108679 10.6579183  4.2571771  7.9043974 24.5040190  3.5065478
#>  [601]  4.2899363 20.6648969 13.3308612 11.1505010  5.2747089  3.6938411
#>  [607]  2.1580081  6.6848680 26.2407329  5.9790238  8.4381617 15.9696087
#>  [613]  6.1676059  4.5670507 25.3564268  3.6195763  5.0271769  2.2582325
#>  [619]  7.2772696  3.9419271  7.0511100  1.8661374 26.5899418 26.1846113
#>  [625] 13.0223706  5.7516152 11.3127937  7.5706262 10.0769425 19.1286478
#>  [631]  4.0886377  5.9356074  2.8194719  6.9382204  4.1250154  3.3917251
#>  [637]  7.4958186 11.4562352  4.4473827 14.1793506  1.1128978  4.3115679
#>  [643]  8.4100075  3.3425641  4.7470871  2.4907350  8.6515318  3.2374730
#>  [649]  3.6080456  4.4458431  5.8002270  3.7135178 25.8411916  4.2543338
#>  [655]  9.6982762  1.2716093  9.0798061 13.0358706  4.1032226  7.8468967
#>  [661]  9.8113120 15.6492945  5.4499843  2.9753828  3.6865098  6.1412147
#>  [667]  4.8352908  8.9260425  5.1931365 18.5219343  3.0974772  9.6008613
#>  [673]  7.3871313  2.5632283 13.3571171  2.2957198  4.2997764  3.0309935
#>  [679]  5.4096627  4.0030148 16.3124373  3.4717761  8.9791134  5.3228918
#>  [685]  2.8482570  6.1749303  5.9150853 10.8274335 12.4356676  4.3455461
#>  [691] 18.1637067  9.3740537  2.7692518  2.7641068 11.3998810  6.7938232
#>  [697]  2.9686776 16.9720142 10.9240542  7.9906303  4.5639021 18.9736828
#>  [703] 12.4948076  6.8738003  3.5303257  3.9896010  2.2013307  4.4027592
#>  [709] 25.0030430 21.0032838 18.3905449 13.6487211  4.2800721  2.1252049
#>  [715]  7.7740541  1.5488830  6.9880567 18.6980605 10.2442805 17.2546660
#>  [721]  9.6520412  4.7068877 13.1934679  7.7317650  4.8982575 11.8395209
#>  [727]  1.8087322 13.0129755  7.5683462  5.8684976  5.3573911 10.5366702
#>  [733]  3.7778987  4.0467899  9.9671181  6.8639686 11.9964340  8.6050798
#>  [739] 17.3025950  9.9825921  1.1601677  3.2446040 11.7511350  7.5782472
#>  [745]  4.2776361  3.6756881 18.1112273  4.4031664 17.2534358 16.7919264
#>  [751]  3.2962750  4.9650553  4.0714632 13.4301804  2.3233389  2.0429369
#>  [757] 34.9653266 17.1087833 22.2227515  3.2307157  5.5168600 11.1148700
#>  [763]  2.8805981  7.5295219  5.4197088 15.8775817 11.2029478 16.7438569
#>  [769]  8.2702258  4.0369333 11.1864586  3.1565744 16.0622261 11.6165984
#>  [775]  7.7401972  5.0541267 10.9543462  8.8915826  7.8396588 18.4527499
#>  [781]  6.5470657 22.0980393  5.4273994  7.0575913 19.0527452  2.3126155
#>  [787]  7.9338122  4.9532497  8.1726064  5.4657536 11.4445546 17.2112477
#>  [793] 15.3801465 11.9595667  7.7217027  3.6583661  7.3393218  2.1696991
#>  [799]  0.9913088 19.2235685  2.5894056  1.6937490 15.6751558  4.5909944
#>  [805]  6.0414492  6.2403290  7.9344356 13.3089502 14.1561256  1.8654830
#>  [811] 10.5052284  8.7941058 12.7575982  1.6623931  7.2095817 15.4072992
#>  [817] 13.4049993  2.8537824  3.0412309 12.0625722  4.8441044 13.3873181
#>  [823]  5.9333515  5.1033463  5.0961139  5.8226695  2.5318408 27.4810690
#>  [829]  3.5506843  9.8064841  6.9596461 27.3428556 19.9179501  5.0647821
#>  [835]  6.9749296 14.9331465 24.5782557 10.7122882  2.7993298  3.4373252
#>  [841] 21.5320597  2.0504889 39.8004260  6.4111905  3.7019834  5.3323535
#>  [847] 13.6835396  9.3378284  2.0957399  6.4382773  7.7597847 10.2637570
#>  [853]  2.6711519  1.1751036  7.3510829  4.1403411  4.2456337  3.5062208
#>  [859]  7.1731418  4.1886790  9.3245235 15.9576281  2.9170845 10.4026234
#>  [865]  6.9923401 17.5205633  7.1460982  2.1009157 10.3115126  5.3350163
#>  [871] 25.8889191  7.3428894  5.0173081  6.5782926  3.9506478 10.2345603
#>  [877] 11.2577392 19.5952032 10.8032782  5.6229439  3.5131901 13.6371267
#>  [883]  6.6038990 13.5088282 16.0498325 14.4897898  5.0310023 19.5315790
#>  [889]  4.4255755  6.4717850 11.6998877  6.7551597 13.5062437  6.4831803
#>  [895] 12.2810819  7.7102884  4.7754016 10.3277705  2.9418696  3.6290671
#>  [901]  2.4797651  9.0757912  8.6584020  2.7774977  8.1161066  7.6952192
#>  [907] 15.4082252  8.8383249 16.5919117  4.7795657  5.6203118  4.4801818
#>  [913]  2.7466245  8.0882892 15.4460806  8.0995376  8.6357037  8.5681995
#>  [919]  6.7865446 18.1676570 11.8527372 32.6419463 10.1751496  3.4914565
#>  [925] 11.0140329  4.5483833  4.6847532  7.4170175 16.6996715  8.5943763
#>  [931] 12.2485583  9.6755197  4.3948043  2.2996357 14.7538538 19.6818120
#>  [937]  7.7627878  1.8527827  3.9247290  2.7166591  6.0457752  7.9333966
#>  [943] 10.1296688  9.1518988  4.0303009  9.6571272 24.5106132 31.3139926
#>  [949]  5.8121298  7.3305232 19.1050137  5.3961917 15.5044425  9.8676572
#>  [955]  7.3549595  6.1679919 12.6905265  6.4473193  5.3602292  1.7764863
#>  [961]  5.4043410  7.8773318  1.9310471 18.3677527  3.8046094  2.4015479
#>  [967] 28.6020183  1.2522666 14.2046389  5.8098076 11.1003911 10.5043239
#>  [973]  4.3320927  5.4677355  1.5311300  3.7224982  5.5695974 13.3296773
#>  [979] 25.8031313  5.9861348 13.1655200 11.1867201  5.6016347 11.3548393
#>  [985]  9.7916345  8.3222139  3.5557328  6.8087939 12.4621459 10.7485531
#>  [991]  3.8477945  4.9849934  7.0769463 11.1516564  8.0842989  4.6106810
#>  [997]  2.8166545  5.0127537  1.9581793  3.8673264
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 8
#>    harmonic explog   q90 pr_count pr_evi pr_pareto count pareto_alpha
#>       <dbl>  <dbl> <dbl>    <dbl>  <dbl>     <dbl> <dbl>        <dbl>
#>  1     3.25   3.28     4    0.970 0.0302    0.0302  1.52        5.71 
#>  2     8.26   8.45    13    0.913 0.0872    0.0872  2.94        3.58 
#>  3     3.98   4.07     7    0.980 0.0196    0.0196  2.67        2.56 
#>  4    14.0   14.7     53    0.884 0.116     0.116   6.37        2.27 
#>  5    10.1   10.6     17    0.917 0.0834    0.0834  4.47        2.22 
#>  6     4.81   4.98     9    0.982 0.0177    0.0177  3.51        1.82 
#>  7    10.2   10.6     50    0.898 0.102     0.102   3.79        2.93 
#>  8    18.7   23.0     39    0.917 0.0833    0.0833 10.6         0.866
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
#>  5     4    17   130
#>  6     3     9    68
#>  7     3    50   110
#>  8     9    39   577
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
#>  2  0.125  0.00731 
#>  3  0.0501 0.00333 
#>  4  0.319  0.0241  
#>  5  0.194  0.0179  
#>  6  0.0843 0.00501 
#>  7  0.176  0.0134  
#>  8  0.479  0.0457  
#>  9  0.257  0.0167  
#> 10  0.0454 0.00116 
#> # ℹ 990 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 100,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1     2
#>  2     2     1     7
#>  3     3     1     0
#>  4     4     1    61
#>  5     5     1     2
#>  6     6     1     2
#>  7     7     1     4
#>  8     8     1   953
#>  9     9     1     2
#> 10    10     1     0
#> # ℹ 99,990 more rows
# }
```
