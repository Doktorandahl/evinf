# Predictions from evinb object

Predictions from evinb object

## Usage

``` r
# S3 method for class 'evinb'
predict(
  object,
  newdata = NULL,
  type = c("harmonic", "explog", "counts", "pareto_alpha", "evinf", "count_state",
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
'pareto_alpha','evinf', 'count_state', and 'quantile' (scalar), or a
tibble for type 'states', 'all', 'quantile' (vector), 'distribution'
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
#>    [1]  3.2643648  8.2967291  3.9929219 14.0691408 10.1823929  4.8204859
#>    [7] 10.2768259 18.7169004  9.9241351  4.0380569 22.7252215  7.3040607
#>   [13]  7.7261864  2.8985064 10.4356126  8.3801778  6.1249625 12.5681915
#>   [19] 11.1272129  6.4799121 10.2181366  8.0545536  5.2250272  2.2213493
#>   [25] 11.8031116 10.0609838  6.1283827  3.0669485  7.8792003 10.1501705
#>   [31] 20.7437834  8.3756613  8.0907747  8.4053525  2.1291303  4.0492193
#>   [37]  6.8212985  4.7657791 13.8806502 13.3994974  4.7033190  6.9176073
#>   [43] 10.0907473  9.1895697  2.9290853  4.8665028  9.5988184 13.1637628
#>   [49]  7.3577836 14.0805512  7.0415769  3.7213679  8.2233737  2.1577798
#>   [55] 11.8732918 28.3463663  3.7986556  3.3597192 10.0873627  5.5012217
#>   [61] 36.8996838  7.0863146  7.3346010  9.6732450  4.7486175  9.0169214
#>   [67]  2.0037043 19.0812277 10.5170766 19.7959851 10.1578018  6.2211468
#>   [73] 12.4226589  3.0508814  2.0903953  7.9010518  5.9114771 11.8082351
#>   [79]  8.1911329  3.9524092  3.5315665  5.2613179 16.3018110  2.1566917
#>   [85]  7.9466193 11.3492642  9.0937621  4.9837627  6.3482450  6.3857300
#>   [91]  5.0376760 15.9971215 11.8243486  8.5144343 22.2170705 17.4780339
#>   [97]  3.1803711  5.2008330  4.5104797  5.9574985  5.5392003 10.4313554
#>  [103]  2.6407083  6.3893937  3.6503492 22.8785289 10.2428566 11.7017763
#>  [109]  7.0825705 14.1170626  3.7585915  3.8023630 12.5618833  5.2314754
#>  [115]  6.4754446  6.0498433  7.8440943  5.1152818 11.5402730  6.9705728
#>  [121]  6.2402570 20.2379160  5.5794207  5.5189128  4.4651143 10.7890559
#>  [127]  5.5294115  9.2575022  4.1966603  7.4380890  7.4486771  4.7034839
#>  [133]  8.9565459  4.3083284  9.8927445  1.8641198  5.8588127  6.4821214
#>  [139]  4.8276618  9.0393739  2.3494366 16.2944818  2.7290023  5.4980470
#>  [145]  2.5227934  5.7176791 22.5567138  6.0215240  2.2691172  2.3422531
#>  [151] 15.5910449  8.4768305  4.1160036  4.0260872  3.4988037  5.4030791
#>  [157] 15.1930165  5.8421696  3.6033432 28.3367998  8.1468323  6.5258905
#>  [163] 10.3791132 14.8160874 11.4255342 26.0175666  4.2825582  3.7423919
#>  [169]  9.4524745 10.1964034 23.2635953  6.4774532  6.8389874  4.4194484
#>  [175]  3.9722113  4.6489993  9.4511901 25.7090988 12.2857884 17.8297972
#>  [181]  2.0473287 15.3181846 10.0576257  3.7656890  6.8741204  4.0399534
#>  [187] 12.6754685  3.6870511  3.4125832  3.7145869  4.3071314 11.4496599
#>  [193]  6.3811395  7.9274868  3.9938580  3.1477002 19.9984408  4.8262462
#>  [199]  9.8185419  7.3593189  9.6258943 12.5948042 20.5930245 10.2623256
#>  [205]  1.8674118 21.5988007 12.9931206 12.0564681  7.6171934  9.9176066
#>  [211]  6.9305214  9.4541140  6.3859734  3.8224202  8.6867483 18.7181785
#>  [217]  3.9129310  2.7798123  7.3964828  5.1857782  2.1979873  4.5614065
#>  [223]  5.5657637  6.8615578  3.8289954 15.5115149  7.6740621  2.1597312
#>  [229]  4.9592645  9.9737608  3.2580491  1.2856514  5.3582322  8.6081519
#>  [235]  6.5859358  7.1377298  7.6779302  2.5295361 17.0770947 11.2741775
#>  [241]  8.4495643  8.3670667  8.4471546  5.7965834 21.4018171  2.6259586
#>  [247]  5.1587021  7.3383583  7.8759677 13.0255895  9.0488699  9.5819691
#>  [253]  4.2416543  4.0492152 14.7756616 18.1936832  1.1999265  7.8865660
#>  [259] 10.1885490  5.5867519 10.5947403  7.7127293  5.5863386 15.8653179
#>  [265] 16.6736882  6.5670268  3.9324402  3.0131415  7.8880846  3.9569884
#>  [271]  4.1569915  6.4196742  2.6890700 46.5859234  4.9341601 14.5627279
#>  [277]  1.3525663  7.9956463  2.5094771  9.8700871  9.6036907  3.9114999
#>  [283] 10.0533712  4.4930917  5.7328517  4.6094203  5.4218622  8.5564722
#>  [289]  9.4157834 14.6839948  3.7842667 10.6201911  9.1549756  1.9862535
#>  [295] 19.2101492  6.0988139  9.9039014 14.1871897  5.7979427  4.2203979
#>  [301]  9.0932431  2.4699503 31.9528691  8.1708728 12.6218126 20.2474998
#>  [307] 10.2760022 14.1941585  4.8942727  6.2280365 11.3952641  7.7340429
#>  [313]  4.0799677  3.6405434  5.4699514 11.1235984  4.2891874  4.4472305
#>  [319]  3.3998451 10.0616121 12.9366421 18.8737235  9.1910399  2.4531386
#>  [325]  7.0847696  8.1889580  5.9358518 10.6536439  6.9337645 14.5880756
#>  [331]  5.0725505  3.7098409  6.9402489 13.9557744  4.8997069  8.2667904
#>  [337] 18.1656689  5.0205277  6.7622511  6.0938034 19.2588002  4.5773878
#>  [343]  7.1145240  4.1499943  1.1617330  3.0326980 17.6626057  5.7447979
#>  [349]  9.1728297 31.0474848 27.2269641 11.5570440  6.9369303  4.5338915
#>  [355] 26.6693372 12.7236595  5.0402869  5.9066624  1.7053289  5.7531159
#>  [361]  1.4984153 15.5496305  7.3562952  7.4348492  4.1147803  9.0170795
#>  [367] 10.2564428 15.1567512  6.0365789  3.8750507  6.3838562  6.9065830
#>  [373]  2.9867272  4.8244439  3.5863900  5.3423901  5.2092790  5.1714757
#>  [379]  4.4373155 24.7124747 14.8850377 20.2796133  5.3544319  7.0282482
#>  [385] 10.3230390  8.1716795  1.7923966  8.0576335  2.1666790  3.5735217
#>  [391] 23.1571374 13.0584617 16.0986062  9.1791532  7.9443080  3.1419795
#>  [397] 26.0651575  7.8400050  5.3278887  8.5064021 13.7681404 16.8454441
#>  [403]  6.0487324  7.4816652  4.8154638  7.7598432  4.2206885  9.0944095
#>  [409] 18.4430674  4.1519271  5.8285244 12.3109018 11.8903788  4.7816250
#>  [415]  4.3701064 11.7664676 10.1768716  4.1336489  1.9570379 13.3292547
#>  [421] 11.6681963  3.4497252  4.3394591  1.4846445 10.3353960 15.1595699
#>  [427]  2.6055467  5.0537205  6.1847001  3.5408539  1.8614033 10.2526647
#>  [433]  1.6942008  7.3870551  7.2066587  4.9185104  7.7314937  8.3612778
#>  [439]  4.8375323 10.6493990  6.2851050 32.5422484  5.8312088 13.3246573
#>  [445]  8.0719284  1.7673212  3.2167895  8.0810352  9.4122589  2.1024286
#>  [451] 11.1120902  5.7342179  3.5151462  2.1077581  3.3706989  6.3284500
#>  [457]  7.2929388  1.2864537  4.1391441  6.4677845  6.6236379 27.8294544
#>  [463] 10.9989887  9.0757506  6.4795870  8.3804942  4.2689604  7.1933831
#>  [469] 21.3372736 19.4810985  4.6944538  3.8944242 11.3074708  8.5066655
#>  [475] 11.1053244  4.1166226  5.7199703  6.6008003 20.1950384  5.7515075
#>  [481]  4.9988293  4.4578869  6.0532319  4.4241509 30.0123020 32.4240856
#>  [487]  4.5125752  2.9156690  2.9054740 10.8656710  4.0484906 34.3914516
#>  [493]  5.1770210  5.1627790 39.1920192  4.1715572  7.1657736  3.5516595
#>  [499]  8.6664960  3.9404146  7.9557952  5.5414837  2.3899435  6.6690172
#>  [505]  9.4012627 22.5014715  2.1305393  4.0388062 11.3781554  2.5901996
#>  [511]  1.9039277  4.9170753  3.9842579  8.4093547  6.5621978  6.6625955
#>  [517]  6.6588516  6.1592910  6.8576014  9.4105069  7.6797934  9.5763988
#>  [523]  2.5575288 11.5458156  9.2726132  2.2057924  7.5863321 11.7709756
#>  [529] 13.6604945  7.6859410  3.9586121 15.0697002 16.2319130  5.5797913
#>  [535] 12.7844208  5.6471033  6.9442297 15.4106323 12.0731940  4.0160258
#>  [541]  3.9659182 10.6841025  7.9677815  7.4200614 18.7923860  5.3784366
#>  [547]  3.5030742  8.3855514  1.9831176  6.5932139  7.9550233  4.8305749
#>  [553]  2.3712444  4.1830453 12.7238229  3.3027826  1.6280918  8.9559344
#>  [559]  7.2923842  6.5896847  3.8384441  8.6201716 13.2132312  3.5408810
#>  [565]  6.5697222 23.2672480  6.0004471  7.1871743  3.2969050 15.2287471
#>  [571]  3.0227896 14.3216122 13.1065055  5.9160310 16.3154991 16.6085099
#>  [577] 10.3612107 17.4528623  1.8225388  2.6081958  4.6346375  8.1748751
#>  [583] 20.8159633 18.1229328  6.8142713 12.6231722 10.5457672 10.3860919
#>  [589]  6.6496103  5.2826129  7.7442168  6.0119244 19.0890152  3.8393041
#>  [595]  2.2137025 10.6811937  4.2729708  7.9179805 24.4527232  3.5157126
#>  [601]  4.3028161 20.7325867 13.3576290 11.1916978  5.2894394  3.7062231
#>  [607]  2.1630965  6.7096718 26.3378312  5.9990062  8.4712657 15.9608778
#>  [613]  6.1893491  4.5743507 25.4634777  3.6314149  5.0398950  2.2621397
#>  [619]  7.2996034  3.9553967  7.0739938  1.8701563 26.6442426 26.2395643
#>  [625] 13.0630799  5.7592392 11.3630931  7.5918706 10.0820098 19.1908555
#>  [631]  4.0994162  5.9435316  2.8282334  6.9523588  4.1315431  3.4013897
#>  [637]  7.5252229 11.4911420  4.4610599 14.2019249  1.1151671  4.3244463
#>  [643]  8.4383754  3.3525424  4.7634373  2.4953279  8.6836658  3.2434957
#>  [649]  3.6201335  4.4596439  5.8175145  3.7220233 25.9116214  4.2621471
#>  [655]  9.7306318  1.2744923  9.1035649 13.0634576  4.1090289  7.8758872
#>  [661]  9.8469574 15.6962424  5.4634474  2.9831811  3.6922078  6.1513304
#>  [667]  4.8425384  8.9523649  5.2109934 18.6051247  3.1040085  9.6424535
#>  [673]  7.4005085  2.5684180 13.3869246  2.3010842  4.3054834  3.0402468
#>  [679]  5.4294461  4.0168212 16.3644611  3.4835495  9.0126646  5.3417520
#>  [685]  2.8554782  6.1955874  5.9212420 10.8580188 12.4904453  4.3584126
#>  [691] 18.1845834  9.3929255  2.7752092  2.7726395 11.4348595  6.8109402
#>  [697]  2.9714048 16.9719545 10.9722618  8.0080449  4.5811263 19.0343481
#>  [703] 12.4921884  6.9027493  3.5366621  3.9991192  2.2063181  4.4146495
#>  [709] 25.0045880 21.0288962 18.4804172 13.6848433  4.2940484  2.1311709
#>  [715]  7.7917146  1.5512752  6.9959838 18.7943581 10.2676195 17.3012441
#>  [721]  9.6693647  4.7232072 13.2559068  7.7581637  4.9108998 11.8493467
#>  [727]  1.8134675 13.0665436  7.5923353  5.8913072  5.3779656 10.5672930
#>  [733]  3.7843701  4.0607601 10.0067559  6.8817525 12.0510381  8.6095680
#>  [739] 17.3595319 10.0254810  1.1627322  3.2551803 11.7938982  7.6070750
#>  [745]  4.2916567  3.6857862 18.1435977  4.4191566 17.3079862 16.8463197
#>  [751]  3.3057488  4.9798019  4.0761028 13.4665235  2.3293228  2.0489082
#>  [757] 34.9623959 17.1470600 22.1891984  3.2405830  5.5332719 11.1606961
#>  [763]  2.8865307  7.5550299  5.4390545 15.9301676 11.2497173 16.8137066
#>  [769]  8.2829614  4.0493107 11.1834525  3.1643087 16.1014359 11.6660185
#>  [775]  7.7671151  5.0662397 10.9901974  8.9221346  7.8551211 18.4920946
#>  [781]  6.5582449 22.1036061  5.4409498  7.0797566 19.0608621  2.3184053
#>  [787]  7.9541613  4.9686514  8.2003085  5.4802609 11.4497262 17.2327504
#>  [793] 15.3667968 12.0140810  7.7431825  3.6715091  7.3517010  2.1757566
#>  [799]  0.9932685 19.2611725  2.5964572  1.6975980 15.7237229  4.6073566
#>  [805]  6.0583157  6.2660307  7.9481831 13.3703337 14.1920854  1.8696912
#>  [811] 10.5388018  8.8220551 12.7983843  1.6667706  7.2325573 15.4812566
#>  [817] 13.4514947  2.8615191  3.0491322 12.0954697  4.8587296 13.4461765
#>  [823]  5.9546008  5.1212928  5.1150210  5.8417874  2.5379670 27.6248574
#>  [829]  3.5602551  9.8254169  6.9744608 27.3915202 19.9302553  5.0841609
#>  [835]  6.9929515 15.0012356 24.7138027 10.7419151  2.8066871  3.4447928
#>  [841] 21.6465814  2.0535629 39.9943316  6.4355056  3.7137016  5.3514077
#>  [847] 13.7390855  9.3739295  2.0991534  6.4604120  7.7819932 10.3099618
#>  [853]  2.6785268  1.1775109  7.3577227  4.1472448  4.2540211  3.5138537
#>  [859]  7.1912350  4.2018866  9.3534639 16.0032401  2.9258814 10.4059853
#>  [865]  7.0139135 17.5978515  7.1746505  2.1052314 10.3396106  5.3499383
#>  [871] 25.9486662  7.3633129  5.0258944  6.5974511  3.9619413 10.2607271
#>  [877] 11.2770980 19.6003653 10.8333831  5.6453892  3.5209195 13.6695268
#>  [883]  6.6307386 13.5120055 16.1062913 14.5517167  5.0436558 19.6245281
#>  [889]  4.4408492  6.4920926 11.7187904  6.7783101 13.5489113  6.4970105
#>  [895] 12.3240879  7.7390007  4.7890951 10.3704232  2.9440517  3.6401761
#>  [901]  2.4845984  9.1080117  8.6946820  2.7844160  8.1431884  7.6952978
#>  [907] 15.4286364  8.8732029 16.6067377  4.7931322  5.6383825  4.4915171
#>  [913]  2.7516362  8.1019208 15.5065660  8.1060448  8.6536182  8.5954791
#>  [919]  6.8014081 18.2300383 11.9027297 32.7392103 10.2101040  3.5037210
#>  [925] 11.0487681  4.5626438  4.6901414  7.4407435 16.7341028  8.6112116
#>  [931] 12.3018301  9.7079163  4.4094999  2.3037234 14.7575170 19.7584147
#>  [937]  7.7937363  1.8577523  3.9373097  2.7245477  6.0608178  7.9615032
#>  [943] 10.1588071  9.1856394  4.0374605  9.6857245 24.5161055 31.4103029
#>  [949]  5.8320910  7.3542379 19.1466737  5.4110733 15.5133806  9.8972298
#>  [955]  7.3648783  6.1867670 12.7509680  6.4705338  5.3811152  1.7815066
#>  [961]  5.4188994  7.9053115  1.9330305 18.4531247  3.8128596  2.4081305
#>  [967] 28.5736106  1.2550197 14.2411758  5.8327930 11.1367014 10.5326325
#>  [973]  4.3461687  5.4839308  1.5338020  3.7298420  5.5906768 13.3548024
#>  [979] 25.9082473  6.0032204 13.1889778 11.2012899  5.6106788 11.3743673
#>  [985]  9.8076193  8.3543210  3.5644371  6.8374194 12.5124943 10.7978232
#>  [991]  3.8593224  5.0028060  7.1019421 11.1850880  8.1166786  4.6236910
#>  [997]  2.8249091  5.0238687  1.9632057  3.8768249
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 8
#>    harmonic explog   q90 pr_count pr_evi pr_pareto count pareto_alpha
#>       <dbl>  <dbl> <dbl>    <dbl>  <dbl>     <dbl> <dbl>        <dbl>
#>  1     3.26   3.29     4    0.970 0.0302    0.0302  1.52        5.50 
#>  2     8.30   8.50    13    0.913 0.0872    0.0872  2.94        3.48 
#>  3     3.99   4.08     7    0.980 0.0196    0.0196  2.67        2.50 
#>  4    14.1   14.8     53    0.884 0.116     0.116   6.37        2.22 
#>  5    10.2   10.7     17    0.917 0.0834    0.0834  4.47        2.18 
#>  6     4.82   4.99     9    0.982 0.0177    0.0177  3.51        1.79 
#>  7    10.3   10.6     50    0.898 0.102     0.102   3.79        2.86 
#>  8    18.7   22.9     39    0.917 0.0833    0.0833 10.6         0.867
#>  9     9.92  10.6     17    0.951 0.0490    0.0490  6.18        1.54 
#> 10     4.04   4.08     6    0.963 0.0369    0.0369  1.88        4.82 
#> # ℹ 990 more rows
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 1,000 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     1     4    61
#>  2     2    13    93
#>  3     2     7    65
#>  4     6    53   150
#>  5     4    17   132
#>  6     3     9    68
#>  7     3    50   112
#>  8     9    39   576
#>  9     5    17   140
#> 10     1     6    65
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
#>  1  0.0337 0.000669
#>  2  0.125  0.00782 
#>  3  0.0501 0.00346 
#>  4  0.319  0.0249  
#>  5  0.194  0.0184  
#>  6  0.0843 0.00510 
#>  7  0.176  0.0140  
#>  8  0.479  0.0457  
#>  9  0.257  0.0169  
#> 10  0.0454 0.00131 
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
