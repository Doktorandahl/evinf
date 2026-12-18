# Predictions from evzinb object

Predictions from evzinb object

## Usage

``` r
# S3 method for class 'evzinb'
predict(
  object,
  newdata = NULL,
  type = c("harmonic", "explog", "counts", "pareto_alpha", "zi", "evinf", "count_state",
    "states", "all", "quantile", "distribution", "exceedance", "draws", "ev_params"),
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
  'exceedance' for exceedance probabilities (see \`threshold\`), 'draws'
  for predictive draws (see \`n_draws\`), and 'ev_params' for the EV
  state's parameters per row: the tail index \`alpha\`, the GPD scale
  \`kappa\` (\`C_EV\` for an \`ev = "pareto"\` fit), \`kappa_ratio\`
  (\`kappa / C_EV\`), and the shape \`xi = 1/alpha\` and scale \`sigma =
  kappa/alpha\` of the exceedances \`Y - C_EV\` in the usual EVT
  parametrisation.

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
  'long'\`), \`'exceedance'\`, \`'draws'\` and \`'ev_params'\`.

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
(\`format = 'long'\`), 'exceedance', 'draws', 'ev_params', or if
confint=T; a matrix for 'distribution' with \`format = 'matrix'\`.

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

For an `evinf_family(ev = "gpd")` fit every one of these uses the
discretised generalized Pareto instead, at the fitted per-row scale
\\\kappa_i\\, under the same convention: the distribution, quantile,
exceedance, draw and residual computations are exact for the discretised
GPD, and `'harmonic'` and `'explog'` are the harmonic and geometric
means of the continuous GPD, \\Y = C + \kappa (e^T - 1)\\ with \\T
\sim\\ Exp(\\\alpha\_{PL}\\). These have no closed form; they are the
Pareto's closed forms plus a correction integrated by Gauss-Legendre
quadrature (relative error below 1e-10), and equal the Pareto's exactly
at \\\kappa_i = C\\. `clamp_alpha_pl` and the `alpha_pl_floor` apply to
\\\alpha\_{PL}\\ as for a Pareto fit.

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
predict(model)
#>    [1]  2.5799837  6.5963171  3.5074327 11.5151565  8.5186527  4.2987397
#>    [7]  8.3067133 15.8237260  8.5261382  3.2135135 19.0251815  6.1529432
#>   [13]  6.7711588  2.6533210  8.5132322  7.1032971  5.2545731 10.7328533
#>   [19]  9.4978004  4.5733534  8.5727164  6.4320126  4.2032578  1.8766372
#>   [25]  9.7629876  8.6691098  5.3234304  2.5667021  6.8640714  8.3326976
#>   [31] 17.3777411  7.1448680  6.9228698  7.1359287  1.7380113  3.3500846
#>   [37]  5.8294272  3.8173180 10.4983049 11.1739948  3.8727972  5.7974434
#>   [43]  8.6167572  7.8600041  2.1297017  3.9828679  7.7988758 10.9273849
#>   [49]  6.0964632 11.6749213  5.8738026  3.1272968  7.0723512  1.4731166
#>   [55]  9.4235265 23.6746352  2.9707881  2.9438688  7.5872529  4.7023934
#>   [61] 30.7946425  5.5363212  5.7059605  8.2825088  4.2100717  7.8582831
#>   [67]  1.7595351 16.1790418  8.9863749 16.2250195  8.1898416  5.4195113
#>   [73] 10.4091759  2.5734738  1.5708085  6.7953143  5.2189202 10.1756149
#>   [79]  6.7451375  3.3640350  2.8694739  4.4576902 13.3815725  1.8406985
#>   [85]  6.6158287  9.6409026  6.9769517  4.2747018  5.1280269  5.3083013
#>   [91]  3.8026457 12.9494171  9.8943723  7.0877696 18.4928628 14.8249825
#>   [97]  2.4522767  4.1937707  3.9750090  4.9899555  4.6800804  8.9605445
#>  [103]  2.0254869  5.4081228  3.0759133 18.7920385  8.7458674  9.9713410
#>  [109]  5.9306223 11.3506961  3.1827662  3.0987189 10.2335285  4.3614230
#>  [115]  5.6692797  4.9860598  6.7685326  4.3937862  9.6802336  6.1178921
#>  [121]  5.3246347 16.9380403  4.8205894  4.7441879  3.4693777  9.2460748
#>  [127]  4.6929111  8.1441476  3.6553615  6.3870439  5.7192022  4.1189982
#>  [133]  7.6565402  3.8646912  8.2487457  1.4908428  5.1232835  5.5812842
#>  [139]  3.8041184  7.7436624  1.9913775 13.3774324  2.4675463  4.3742066
#>  [145]  2.0636139  4.9540837 18.9251692  5.1326645  1.8584729  2.0732158
#>  [151] 13.2757580  7.1757895  3.3321284  3.5676878  3.0618210  4.7777037
#>  [157] 12.5991166  5.0014944  3.1248560 23.7302300  6.9540730  5.3037012
#>  [163]  8.5656717 12.3932596 10.0143879 21.8629040  3.4660141  3.2863385
#>  [169]  8.1597084  8.6549970 19.3648663  5.5309888  5.5754274  3.3408251
#>  [175]  3.1649096  3.6090551  7.9440009 20.8141342 10.4341546 14.8608751
#>  [181]  1.4465745 12.7498928  8.5123655  3.3251128  5.5051074  2.8444968
#>  [187] 10.2860559  3.1734855  2.4219803  3.2612378  3.3840378  9.6835667
#>  [193]  5.5782608  6.1147326  3.6036137  2.7284642 16.5974601  4.2022815
#>  [199]  8.4989812  6.3437537  8.3266835  9.0171579 17.4248272  8.9286697
#>  [205]  1.5933844 17.1126828 10.8977596 10.1314448  6.2244945  7.6849279
#>  [211]  6.0767576  7.3886086  5.3832762  3.3461638  6.6655719 14.9805947
#>  [217]  3.0395042  2.4174530  5.9137986  4.3031751  1.9459689  3.3543212
#>  [223]  4.7183163  5.8280610  3.2254030 12.5886939  6.6149492  1.8716677
#>  [229]  3.2165726  8.3873809  2.8195155  1.1076603  4.4976531  7.3001742
#>  [235]  5.7174268  5.7975524  6.3696808  2.1151851 14.2856495  9.7162133
#>  [241]  7.0113058  5.6005782  7.3297628  5.0834026 18.0028002  2.3343471
#>  [247]  4.0526775  6.2409658  6.7047801 11.1036206  7.5933990  7.6419117
#>  [253]  2.9172452  3.1319316 12.5067032 15.2602106  1.0153378  6.5764289
#>  [259]  8.4581359  4.9086190  8.9093332  6.6781662  4.8573057 13.3803482
#>  [265] 13.9095251  5.4988991  3.2182342  2.6378514  6.8146023  3.0592215
#>  [271]  3.3071746  5.1741683  2.0134011 39.2786197  3.4895632 11.4215825
#>  [277]  1.1643979  6.4489272  2.1517492  8.2243801  8.3110318  3.1771521
#>  [283]  6.9818673  3.2755477  4.8538482  3.9745025  4.5960805  6.6355918
#>  [289]  7.2493570 12.0555709  2.9862518  8.9045614  7.5422544  1.5813977
#>  [295] 11.0503966  5.1273465  8.3987462 11.6332838  4.9503707  3.4475356
#>  [301]  7.4376911  1.9317701 26.7717708  7.0949161  9.4006204 16.7097622
#>  [307]  8.8033615 12.0558374  4.2733872  5.0578564  9.5946452  6.0441772
#>  [313]  3.4162785  3.0658375  4.6039303  9.3073135  3.6598064  3.4840064
#>  [319]  3.0496063  7.9897213 10.8118377 15.2682202  7.6540802  2.2308496
#>  [325]  5.8207843  6.9748675  4.7486268  9.1012636  6.1251137 12.3497330
#>  [331]  4.3748425  3.3015442  5.9287069 11.7226032  4.2056037  6.7779028
#>  [337] 15.3327347  4.0494639  5.7355008  5.1921729 16.2676175  3.9751755
#>  [343]  6.0690368  3.3402026  0.9183919  2.4495262 14.9142325  4.9706449
#>  [349]  7.6486041 26.0021585 22.7745783  9.3367308  5.7816831  3.7024660
#>  [355] 22.3469293 10.7134842  4.4656742  5.1110618  1.4651456  4.9804608
#>  [361]  1.3724772 13.1933825  6.4416788  6.4382563  3.0513048  7.6633245
#>  [367]  8.7789652 12.8830435  5.1655851  3.3968338  5.3685312  5.8412551
#>  [373]  2.4191557  3.9058194  2.9236704  4.4423421  4.0829336  4.3713587
#>  [379]  3.5424486 20.5884568 12.5657100 17.0754524  4.6791656  6.0329560
#>  [385]  8.3196606  6.9043322  1.6062805  6.9150883  1.7222560  3.0754702
#>  [391] 19.4452587 11.0098272 13.3511229  7.4237108  6.7250791  2.6690683
#>  [397] 21.8493141  6.3750841  4.5346231  6.8043079 10.5182834 13.7942437
#>  [403]  5.1981987  6.4639569  4.1607569  6.7158342  3.5058296  7.8931821
#>  [409] 15.6437643  3.6168586  4.6791719 10.2397768  9.9934759  3.9684961
#>  [415]  3.7556503  9.8685380  8.4131170  3.2628035  1.5428202 10.1998929
#>  [421]  9.1474630  2.8875817  3.1458534  1.0787777  8.0529926 12.5928255
#>  [427]  2.3393791  4.2914432  5.3532870  2.9710801  1.6600752  8.2311405
#>  [433]  1.2018082  5.9493786  5.7782852  4.1413905  5.3402825  7.0663874
#>  [439]  3.8082605  8.1157599  5.3086832 27.1531611  4.9638871 10.9281948
#>  [445]  6.9930313  1.6486881  2.6600336  7.1970304  7.8406621  1.8780810
#>  [451]  9.3937978  4.8762657  2.9852748  1.7977191  2.9100549  5.4136543
#>  [457]  6.0160039  1.0148028  3.4504569  4.8693346  5.6734944 22.8201106
#>  [463]  8.8947807  7.7300424  5.5875401  6.2056091  3.7355395  5.6809103
#>  [469] 17.8055612 16.4097536  4.1774974  3.4937431  9.7741065  7.2854919
#>  [475]  8.7119037  3.6217876  4.2003538  5.5655597 16.9835239  4.8894368
#>  [481]  4.3158585  3.8933568  5.1394838  3.7277394 24.5276979 26.7785623
#>  [487]  3.6441411  2.4794965  2.6111647  8.9418562  3.4257780 28.8509607
#>  [493]  4.4884662  4.0538983 31.4982139  3.5769112  6.0783689  2.7434351
#>  [499]  7.4795585  3.4676725  6.4456239  4.8192103  1.9426214  5.7654011
#>  [505]  7.6026365 18.7487282  1.7370934  3.1196248  9.4535014  2.1452558
#>  [511]  1.7760864  4.2536127  3.5374455  7.0327527  5.5732987  5.6301472
#>  [517]  5.6869950  4.8771750  5.8446262  6.7825663  6.7621723  7.9324245
#>  [523]  1.8162194  9.8814836  7.9543462  1.9423649  6.3902080  9.8198106
#>  [529] 11.5126192  5.6603605  3.3991833 11.9316274 13.8858704  4.4691218
#>  [535]  9.7558824  4.8943744  5.8593741 11.6557621 10.0728303  3.1857244
#>  [541]  3.2549389  8.9922141  6.7160696  6.4646474 15.9735317  4.5303905
#>  [547]  2.9411133  7.1086795  1.6960537  5.3861297  6.7170780  4.0669432
#>  [553]  1.8602024  3.4864661 10.0957865  2.7414205  1.2763426  7.4118267
#>  [559]  6.3361467  5.6761571  3.2820274  7.3211071 11.0711341  2.8990495
#>  [565]  5.7050977 19.5202826  4.3868379  5.9735022  2.6245062 12.7677490
#>  [571]  2.5731964 12.3013290 10.7961805  4.9350397 13.7805461 13.9569336
#>  [577]  8.0628463 14.1133588  1.6042402  2.1948037  4.1383704  6.4716094
#>  [583] 17.6127252 15.2657034  5.4932741  9.9555577  9.1237224  8.4914144
#>  [589]  5.4722254  4.5214960  6.6610557  5.2031221 15.7874722  3.0864666
#>  [595]  2.0312748  9.1196111  3.2894056  6.8845211 20.4469088  2.9913139
#>  [601]  3.5776102 17.2070917 11.3388871  9.2480220  4.4878079  3.0485424
#>  [607]  1.8375648  5.5098303 21.7356265  4.9297792  6.8922674 13.6061494
#>  [613]  5.1431823  4.0870805 20.7958364  2.8154042  4.3282517  2.0246512
#>  [619]  6.1951900  2.9756109  5.9684397  1.6099713 22.2997570 21.9576169
#>  [625] 10.9393520  5.1157151  8.9132998  6.4854687  8.7686829 15.9420718
#>  [631]  3.5669322  5.2683015  2.0222462  6.0292163  3.7096126  2.8272792
#>  [637]  5.9003169  9.6643807  3.7974704 12.0657784  0.9196365  3.6015682
#>  [643]  6.9922745  2.7323052  3.7768343  2.2187384  7.0545257  2.9168307
#>  [649]  2.5089316  3.6800353  4.8929639  3.2329617 21.6140540  3.7981444
#>  [655]  8.1512012  1.1093539  7.7674432 11.0869061  3.6864794  6.3758219
#>  [661]  8.1606372 13.1246505  4.7502904  2.5174623  3.3345167  5.4052922
#>  [667]  4.3245077  7.5422250  4.1904818 14.8634710  2.7207273  7.2878246
#>  [673]  6.4455933  2.2593187 11.3402666  1.9675470  3.8670317  2.3959832
#>  [679]  4.2173114  3.2830093 13.6339405  2.8198512  7.4314691  4.2389987
#>  [685]  2.4237046  5.2053773  5.2859632  9.1549208  9.7649987  3.7337628
#>  [691] 15.3529210  8.0776270  2.4784912  1.9633105  9.6139364  5.8339171
#>  [697]  2.7606895 14.4033021  8.6171575  6.9135133  3.5265145 15.8300749
#>  [703] 10.7841961  4.9220696  3.1423321  3.5142419  1.8955847  3.7557312
#>  [709] 20.9583947 17.7494877 14.3494217 11.5286459  3.4584862  1.6028568
#>  [715]  6.7234690  1.4022134  6.1825920 13.9649246  8.7710094 14.4935748
#>  [721]  8.3333610  3.9041067  9.8336100  6.4957421  4.2676499 10.1917683
#>  [727]  1.4033177 10.5997346  6.3449127  4.6840598  4.2516746  8.8961520
#>  [733]  3.3684034  3.3213427  8.1466819  5.9252977  7.3725366  7.6108561
#>  [739] 14.4271176  7.9313238  0.9102742  2.6773602  9.6965959  6.0739354
#>  [745]  3.5966150  3.1929698 15.2833723  3.5359527 14.4110029 14.0092356
#>  [751]  2.8386081  4.2629250  3.6907893 11.3449137  1.9350174  1.6745963
#>  [757] 29.2437136 14.4253421 18.6372926  2.5924408  4.6514034  9.0207798
#>  [763]  2.5362677  6.3337495  4.3083796 13.2319015  9.0609546 13.6479489
#>  [769]  7.2109753  3.4443476  9.7279508  2.7837695 13.5435047  9.2135238
#>  [775]  6.4847473  4.4233703  9.1544010  7.4564836  6.8080609 15.5411700
#>  [781]  5.7521239 18.5805586  4.7278947  5.9206877 16.0919500  1.9451016
#>  [787]  6.7863374  4.1238886  6.7861067  4.7395333  9.8906585 14.6274675
#>  [793] 13.1450449  9.3250948  6.6152002  2.7430736  6.4123640  1.6779285
#>  [799]  0.8127845 16.1891780  2.1351786  1.4254758 13.1276854  3.4852280
#>  [805]  5.2056555  4.5725274  6.9082936 10.4171457 11.9638589  1.5897169
#>  [811]  8.8502259  7.3747397 10.7069361  1.4056903  6.1144009 11.7859251
#>  [817] 11.1750235  2.4787244  2.6622966 10.2159623  4.0575113 10.7168523
#>  [823]  4.7672749  4.0554189  3.7647558  4.8173724  2.1642625 21.5525179
#>  [829]  3.0926472  8.4426736  6.0584253 22.9394539 16.7984949  3.9821363
#>  [835]  5.9755865 11.8558404 17.7236173  9.0969499  2.3568893  3.0098415
#>  [841] 14.2903620  1.8637519 32.8250061  5.2326556  2.9772362  4.2239648
#>  [847] 11.1842220  7.6758246  1.8902690  5.2868807  6.5824626  6.6497438
#>  [853]  2.1979463  0.9790384  6.5156067  3.6887800  3.7408402  3.0694819
#>  [859]  6.1928373  3.4308337  7.8388412 13.4021471  2.3069279  9.0475551
#>  [865]  5.8806820 14.1359066  5.7364638  1.8400401  8.7718600  4.5385993
#>  [871] 21.6965529  6.2482009  4.4390919  5.6377712  3.3218437  8.7308649
#>  [877]  9.6567896 16.5350333  9.1689535  4.2782231  3.0720819 11.5557737
#>  [883]  4.3207067 11.5837646 13.3375194 11.6414790  4.3892080 15.4865031
#>  [889]  3.6623522  5.4232278 10.0282066  5.6724124 11.3052291  5.6586552
#>  [895] 10.2405355  6.3733695  4.1195203  8.2127575  2.7440085  2.9627960
#>  [901]  2.1952660  7.5765645  6.8885702  2.3701054  6.7563540  6.8518713
#>  [907] 13.0879445  7.2170767 14.0733395  4.1280141  4.6671276  3.8571008
#>  [913]  2.4487916  7.0412096 12.6559452  7.1184574  7.4599976  7.1834770
#>  [919]  5.8797666 15.0978733  9.5739833 27.3362106  8.5207403  2.7226229
#>  [925]  9.2790009  3.8706124  4.2202262  6.2853546 14.1035824  7.4303762
#>  [931]  9.8041898  8.0637772  3.5172642  2.0979372 12.6928059 16.1944240
#>  [937]  6.2786693  1.2432287  3.1631602  2.1768784  5.2053804  6.5237139
#>  [943]  8.5633306  7.5942070  3.5799850  8.1507643 20.5601940 26.1851491
#>  [949]  4.8708239  6.1241299 16.0750133  4.5996618 13.1952246  8.3616435
#>  [955]  6.4660599  5.1905317  9.5489882  5.2117665  4.1841663  1.4464371
#>  [961]  4.6818715  6.5765733  1.8035607 14.5846003  3.3788684  1.9495842
#>  [967] 23.8401532  1.0143257 11.9998251  4.5504178  9.3251854  8.9109030
#>  [973]  3.6528618  4.6920519  1.4072355  3.2871123  3.7404636 11.3478081
#>  [979] 21.2190554  5.0825455 11.2206761  9.6277078  4.9504681  9.7558078
#>  [985]  8.4688240  6.8281486  3.0678965  4.9999167 10.1853333  8.1703534
#>  [991]  3.1871111  4.1011295  5.7953993  9.3879571  6.5420143  3.9081892
#>  [997]  2.2602668  4.3671418  1.5890647  3.3388008
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 10
#>    harmonic explog   q90 pr_zero pr_count pr_evi  pr_zc pr_pareto count
#>       <dbl>  <dbl> <dbl>   <dbl>    <dbl>  <dbl>  <dbl>     <dbl> <dbl>
#>  1     2.58   2.61     4  0.348     0.625 0.0270 0.348     0.0270  1.54
#>  2     6.60   6.80    10  0.312     0.615 0.0730 0.312     0.0730  2.93
#>  3     3.51   3.60     7  0.147     0.835 0.0181 0.147     0.0181  2.66
#>  4    11.5   12.2     41  0.228     0.673 0.0992 0.228     0.0992  6.08
#>  5     8.52   9.03    15  0.203     0.725 0.0714 0.203     0.0714  4.40
#>  6     4.30   4.46     9  0.0994    0.885 0.0156 0.0994    0.0156  3.46
#>  7     8.31   8.66    15  0.275     0.640 0.0857 0.275     0.0857  3.74
#>  8    15.8   19.4     32  0.0780    0.858 0.0644 0.0780    0.0644 10.2 
#>  9     8.53   9.17    16  0.122     0.836 0.0419 0.122     0.0419  5.95
#> 10     3.21   3.26     5  0.330     0.637 0.0328 0.330     0.0328  1.88
#> # ℹ 990 more rows
#> # ℹ 1 more variable: pareto_alpha <dbl>
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 1,000 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     0     4    60
#>  2     1    10    93
#>  3     1     7    64
#>  4     3    41   156
#>  5     2    15   131
#>  6     2     9    64
#>  7     1    15   113
#>  8     7    32   466
#>  9     4    16   134
#> 10     0     5    65
#> # ℹ 990 more rows
# The full predictive distribution (H.2). The tail is heavy, so the default
# support reaches max_support for some rows: give a few rows and a support.
predict(model, newdata = sim_evzinb[1:3, ], type='distribution', support = 0:500)
#> # A tibble: 1,503 × 3
#>     .row     y    prob
#>    <int> <int>   <dbl>
#>  1     1     0 0.583  
#>  2     1     1 0.155  
#>  3     1     2 0.0955 
#>  4     1     3 0.0573 
#>  5     1     4 0.0340 
#>  6     1     5 0.0200 
#>  7     1     6 0.0117 
#>  8     1     7 0.00684
#>  9     1     8 0.00398
#> 10     1     9 0.00231
#> # ℹ 1,493 more rows
predict(model, type='exceedance', threshold = c(10, 100)) # exceedance probs (H.4)
#> # A tibble: 1,000 × 2
#>    p_ge_10 p_ge_100
#>      <dbl>    <dbl>
#>  1  0.0302 0.000841
#>  2  0.102  0.00800 
#>  3  0.0480 0.00351 
#>  4  0.245  0.0246  
#>  5  0.161  0.0175  
#>  6  0.0799 0.00474 
#>  7  0.141  0.0139  
#>  8  0.410  0.0362  
#>  9  0.217  0.0154  
#> 10  0.0400 0.00157 
#> # ℹ 990 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 100,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1     0
#>  2     2     1     0
#>  3     3     1     8
#>  4     4     1     3
#>  5     5     1     4
#>  6     6     1     0
#>  7     7     1     1
#>  8     8     1     2
#>  9     9     1     3
#> 10    10     1     0
#> # ℹ 99,990 more rows
# }
```
