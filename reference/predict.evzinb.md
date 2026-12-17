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
#>    [1]  2.5705663  6.5680813  3.5000204 11.4678806  8.4912240  4.2928734
#>    [7]  8.2723676 15.8318267  8.5098472  3.2013016 18.9905743  6.1332200
#>   [13]  6.7652789  2.6501308  8.4782312  7.0830044  5.2406368 10.7141485
#>   [19]  9.4776850  4.5521278  8.5450553  6.4041910  4.1867678  1.8709713
#>   [25]  9.7283025  8.6584811  5.3120029  2.5582974  6.8553665  8.3009115
#>   [31] 17.3442272  7.1266963  6.9054718  7.1160892  1.7326636  3.3386208
#>   [37]  5.8134352  3.8024668 10.4458237 11.1392821  3.8589507  5.7778888
#>   [43]  8.5970067  7.8414970  2.1216938  3.9680249  7.7674384 10.8908222
#>   [49]  6.0743283 11.6358237  5.8533279  3.1174484  7.0566379  1.4680413
#>   [55]  9.3793842 23.6230620  2.9593607  2.9372216  7.5509575  4.6891183
#>   [61] 30.8317328  5.5123429  5.6803263  8.2662087  4.2032605  7.8491618
#>   [67]  1.7556611 16.1677349  8.9695070 16.1577517  8.1556539  5.4088665
#>   [73] 10.3786572  2.5657619  1.5655031  6.7798036  5.2113344 10.1732335
#>   [79]  6.7197889  3.3541517  2.8593619  4.4439823 13.3319396  1.8358092
#>   [85]  6.5923655  9.6201397  6.9435566  4.2629563  5.1074242  5.2894714
#>   [91]  3.7866564 12.8955337  9.8621249  7.0626016 18.4432899 14.8348531
#>   [97]  2.4430458  4.1773918  3.9670848  4.9729248  4.6649778  8.9481265
#>  [103]  2.0182667  5.3914342  3.0663872 18.7233993  8.7260182  9.9500903
#>  [109]  5.9105414 11.2988175  3.1731444  3.0877098 10.1904576  4.3461719
#>  [115]  5.6596906  4.9675632  6.7550604  4.3819354  9.6514977  6.1092474
#>  [121]  5.3092688 16.9018403  4.8087575  4.7316621  3.4553854  9.2286407
#>  [127]  4.6786990  8.1403829  3.6467754  6.3717411  5.6936835  4.1103624
#>  [133]  7.6379680  3.8597405  8.2209758  1.4862514  5.1135020  5.5674283
#>  [139]  3.7888388  7.7272450  1.9853757 13.3278876  2.4638265  4.3565132
#>  [145]  2.0570104  4.9422954 18.8835371  5.1178695  1.8527026  2.0689259
#>  [151] 13.2778812  7.1549668  3.3198750  3.5611981  3.0542151  4.7706956
#>  [157] 12.5577411  4.9873722  3.1163939 23.6980865  6.9358369  5.2828692
#>  [163]  8.5330342 12.3587250 10.0255988 21.8333779  3.4531528  3.2786573
#>  [169]  8.1488909  8.6336238 19.3030294  5.5155564  5.5534912  3.3270379
#>  [175]  3.1529545  3.5943435  7.9186535 20.7237180 10.4103093 14.8193725
#>  [181]  1.4416529 12.7107525  8.4896008  3.3179724  5.4821138  2.8327907
#>  [187] 10.2417347  3.1649600  2.4124564  3.2541679  3.3707054  9.6596038
#>  [193]  5.5687737  6.0864715  3.5992859  2.7215862 16.5474055  4.1922326
#>  [199]  8.4872190  6.3297804  8.3142450  8.9685560 17.4147341  8.9282301
#>  [205]  1.5888699 17.0234957 10.8671570 10.1030249  6.2002626  7.6495401
#>  [211]  6.0677718  7.3552928  5.3658109  3.3380691  6.6339667 14.9134595
#>  [217]  3.0276295  2.4115525  5.8886705  4.2880852  1.9419520  3.3401704
#>  [223]  4.7034888  5.8107453  3.2148519 12.5334083  6.6009843  1.8671020
#>  [229]  3.2028116  8.3620798  2.8123018  1.1048407  4.4824810  7.2792127
#>  [235]  5.7055386  5.7745578  6.3465355  2.1088486 14.2493729  9.7108409
#>  [241]  6.9857812  5.5730399  7.3177984  5.0744867 17.9976268  2.3291945
#>  [247]  4.0361421  6.2231022  6.6864231 11.0836259  7.5691348  7.6089762
#>  [253]  2.9051024  3.1195333 12.4868443 15.2281281  1.0129296  6.5533999
#>  [259]  8.4285355  4.8999469  8.8817333  6.6661380  4.8465783 13.3561937
#>  [265] 13.8652289  5.4802971  3.2068617  2.6317892  6.8016918  3.0471685
#>  [271]  3.2945156  5.1531983  2.0060792 39.3020273  3.4744351 11.3678136
#>  [277]  1.1617264  6.4219208  2.1460204  8.1955610  8.2988216  3.1656940
#>  [283]  6.9459093  3.2619599  4.8384827  3.9635479  4.5815949  6.6046969
#>  [289]  7.2159098 12.0105770  2.9749187  8.8770861  7.5140363  1.5764041
#>  [295] 10.9920943  5.1105474  8.3757848 11.5892616  4.9363022  3.4351108
#>  [301]  7.4079107  1.9251339 26.7618402  7.0850208  9.3509931 16.6531698
#>  [307]  8.7882364 12.0406006  4.2637083  5.0379506  9.5661492  6.0176670
#>  [313]  3.4051789  3.0563166  4.5890227  9.2766171  3.6492108  3.4701186
#>  [319]  3.0448088  7.9547030 10.7765675 15.2039681  7.6270286  2.2276727
#>  [325]  5.7985599  6.9559037  4.7294066  9.0844174  6.1206657 12.3296527
#>  [331]  4.3635892  3.2953383  5.9124597 11.6887365  4.1941175  6.7513401
#>  [337] 15.3197658  4.0338090  5.7181157  5.1768472 16.2799573  3.9650936
#>  [343]  6.0522321  3.3277238  0.9159078  2.4408305 14.8997184  4.9588315
#>  [349]  7.6218835 25.9969657 22.7903442  9.2978391  5.7614211  3.6889249
#>  [355] 22.3429232 10.6858697  4.4588390  5.0990558  1.4615590  4.9687327
#>  [361]  1.3705114 13.1709186  6.4343992  6.4260523  3.0388084  7.6424282
#>  [367]  8.7605435 12.8749200  5.1510564  3.3887974  5.3507751  5.8231940
#>  [373]  2.4108964  3.8909870  2.9131455  4.4268728  4.0660719  4.3576715
#>  [379]  3.5287807 20.5364788 12.5416091 17.0653343  4.6693713  6.0177602
#>  [385]  8.2834698  6.8834922  1.6033485  6.8987205  1.7164659  3.0672075
#>  [391] 19.4388024 10.9831788 13.3079488  7.3932732  6.7051119  2.6613223
#>  [397] 21.8368554  6.3497294  4.5207765  6.7747587 10.4664675 13.7372749
#>  [403]  5.1844221  6.4508521  4.1502014  6.7036375  3.4939445  7.8854637
#>  [409] 15.6301187  3.6083600  4.6604233 10.2058882  9.9632161  3.9544224
#>  [415]  3.7454421  9.8394113  8.3814973  3.2501620  1.5379051 10.1471007
#>  [421]  9.1033064  2.8784257  3.1326990  1.0754545  8.0160544 12.5488138
#>  [427]  2.3353643  4.2780235  5.3409341  2.9617242  1.6568940  8.1962108
#>  [433]  1.1979437  5.9250672  5.7540339  4.1280961  5.3144158  7.0452880
#>  [439]  3.7929396  8.0771241  5.2917127 27.2101074  4.9493260 10.8867476
#>  [445]  6.9802053  1.6466877  2.6509432  7.1951835  7.8137987  1.8740106
#>  [451]  9.3677729  4.8614124  2.9764735  1.7929507  2.9018433  5.3988374
#>  [457]  5.9934487  1.0119596  3.4385830  4.8472581  5.6582775 22.7316306
#>  [463]  8.8563578  7.7098883  5.5741192  6.1765487  3.7273401  5.6561712
#>  [469] 17.7622004 16.3953034  4.1712821  3.4885724  9.7727303  7.2680158
#>  [475]  8.6702704  3.6138872  4.1815986  5.5477774 16.9639852  4.8748825
#>  [481]  4.3048761  3.8841549  5.1237312  3.7159292 24.4259452 26.6796243
#>  [487]  3.6303943  2.4724210  2.6064103  8.9084131  3.4147876 28.8063550
#>  [493]  4.4773480  4.0372372 31.3088595  3.5663938  6.0602687  2.7328652
#>  [499]  7.4652250  3.4605170  6.4196153  4.8085645  1.9364001  5.7523817
#>  [505]  7.5704072 18.7007577  1.7317335  3.1072654  9.4196591  2.1385818
#>  [511]  1.7743396  4.2425206  3.5312096  7.0091395  5.5565394  5.6125400
#>  [517]  5.6711048  4.8566817  5.8279961  6.7483436  6.7585734  7.9039415
#>  [523]  1.8096294  9.8684543  7.9388601  1.9381518  6.3698565  9.7864057
#>  [529] 11.4855836  5.6342084  3.3892653 11.8768318 13.9075751  4.4512348
#>  [535]  9.7055923  4.8827068  5.8408293 11.5965715 10.0407198  3.1735645
#>  [541]  3.2435214  8.9662117  6.6948494  6.4537596 15.9693647  4.5158124
#>  [547]  2.9318933  7.0880039  1.6912387  5.3652196  6.6962768  4.0538964
#>  [553]  1.8539059  3.4748422 10.0479457  2.7324989  1.2723059  7.3842715
#>  [559]  6.3252227  5.6623091  3.2721442  7.3011411 11.0396106  2.8890378
#>  [565]  5.6935592 19.5386693  4.3674887  5.9522052  2.6150108 12.7350671
#>  [571]  2.5658565 12.2949948 10.7567401  4.9177838 13.7607328 13.9273451
#>  [577]  8.0257656 14.0491009  1.6008083  2.1883476  4.1328509  6.4436854
#>  [583] 17.6042021 15.2330227  5.4707997  9.9100841  9.1191490  8.4582171
#>  [589]  5.4516436  4.5083919  6.6462530  5.1910277 15.7356757  3.0749193
#>  [595]  2.0287058  9.0996525  3.2761957  6.8748560 20.4904694  2.9825956
#>  [601]  3.5654987 17.1556283 11.3201259  9.2146474  4.4741681  3.0377428
#>  [607]  1.8325733  5.4889552 21.6609924  4.9113508  6.8647976 13.6167693
#>  [613]  5.1248100  4.0816296 20.7023223  2.8045865  4.3165331  2.0209381
#>  [619]  6.1769262  2.9636352  5.9495010  1.6059921 22.2638206 21.9208827
#>  [625] 10.9076530  5.1104615  8.8725010  6.4684467  8.7669757 15.8946163
#>  [631]  3.5578120  5.2616904  2.0146995  6.0168567  3.7046870  2.8180748
#>  [637]  5.8740274  9.6370414  3.7857261 12.0511259  0.9173487  3.5894586
#>  [643]  6.9665610  2.7228625  3.7618359  2.2143813  7.0254797  2.9119549
#>  [649]  2.4989140  3.6671019  4.8770023  3.2249973 21.5633250  3.7920545
#>  [655]  8.1250724  1.1066383  7.7490129 11.0672540  3.6814547  6.3495325
#>  [661]  8.1315309 13.0889137  4.7394033  2.5099627  3.3301796  5.3966219
#>  [667]  4.3192234  7.5186542  4.1740359 14.7906568  2.7145637  7.2519079
#>  [673]  6.4358670  2.2543509 11.3187905  1.9623045  3.8621614  2.3873607
#>  [679]  4.1995067  3.2710451 13.5939727  2.8096103  7.4038052  4.2217735
#>  [685]  2.4167410  5.1880040  5.2810014  9.1279749  9.7169974  3.7227428
#>  [691] 15.3415298  8.0638997  2.4734095  1.9560215  9.5864924  5.8185325
#>  [697]  2.7588409 14.4080827  8.5779797  6.9003775  3.5121508 15.7774807
#>  [703] 10.7890512  4.8996351  3.1365611  3.5063183  1.8906993  3.7445935
#>  [709] 20.9656427 17.7292799 14.2780406 11.4974275  3.4454905  1.5974148
#>  [715]  6.7099796  1.3998761  6.1761824 13.8902366  8.7536693 14.4591867
#>  [721]  8.3187674  3.8900632  9.7810031  6.4739229  4.2572113 10.1868794
#>  [727]  1.3988616 10.5563607  6.3230831  4.6648910  4.2343585  8.8690549
#>  [733]  3.3625899  3.3092410  8.1141128  5.9111337  7.3360168  7.6075900
#>  [739] 14.3832925  7.8962363  0.9077846  2.6680676  9.6584314  6.0479063
#>  [745]  3.5844735  3.1842624 15.2621337  3.5222851 14.3635843 13.9618109
#>  [751]  2.8302956  4.2504605  3.6869076 11.3175172  1.9292021  1.6692311
#>  [757] 29.2598070 14.3983556 18.6680403  2.5831821  4.6361998  8.9833373
#>  [763]  2.5306444  6.3126389  4.2907438 13.1858668  9.0227581 13.5921397
#>  [769]  7.2003586  3.4336252  9.7325864  2.7771128 13.5150820  9.1698684
#>  [775]  6.4624504  4.4135531  9.1224440  7.4315147  6.7966514 15.5139753
#>  [781]  5.7440032 18.5832873  4.7169079  5.9004365 16.0913147  1.9394566
#>  [787]  6.7682217  4.1095218  6.7609538  4.7276349  9.8893349 14.6104094
#>  [793] 13.1584991  9.2811762  6.5980532  2.7322557  6.4018482  1.6722913
#>  [799]  0.8108050 16.1639348  2.1283921  1.4216554 13.0904771  3.4707021
#>  [805]  5.1918373  4.5521707  6.8984942 10.3678082 11.9372584  1.5855518
#>  [811]  8.8234968  7.3495434 10.6749894  1.4016585  6.0954786 11.7226602
#>  [817] 11.1382236  2.4718817  2.6553979 10.1908882  4.0438469 10.6692365
#>  [823]  4.7478627  4.0390200  3.7484149  4.7997062  2.1583119 21.4388528
#>  [829]  3.0843876  8.4291149  6.0471440 22.9088543 16.7949033  3.9658695
#>  [835]  5.9593761 11.8010904 17.6214211  9.0740581  2.3497923  3.0028407
#>  [841] 14.2093198  1.8608630 32.6704187  5.2121597  2.9662955  4.2066208
#>  [847] 11.1394239  7.6460716  1.8870266  5.2665604  6.5624375  6.6172447
#>  [853]  2.1908665  0.9766089  6.5104050  3.6826570  3.7332316  3.0623379
#>  [859]  6.1785739  3.4184623  7.8128908 13.3678330  2.2987138  9.0472732
#>  [865]  5.8609774 14.0740747  5.7126434  1.8358204  8.7501407  4.5247925
#>  [871] 21.6554094  6.2297614  4.4315750  5.6220912  3.3111662  8.7109008
#>  [877]  9.6435652 16.5369488  9.1456735  4.2598643  3.0648399 11.5321084
#>  [883]  4.3014383 11.5847203 13.2933099 11.5868643  4.3788449 15.4124464
#>  [889]  3.6491630  5.4045720 10.0155907  5.6530432 11.2677255  5.6480347
#>  [895] 10.2062142  6.3494350  4.1079633  8.1748665  2.7422744  2.9523318
#>  [901]  2.1906449  7.5501631  6.8586802  2.3634243  6.7317638  6.8531947
#>  [907] 13.0757089  7.1882130 14.0662707  4.1165847  4.6503900  3.8465539
#>  [913]  2.4440943  7.0297007 12.6025168  7.1149590  7.4467538  7.1588415
#>  [919]  5.8666305 15.0434224  9.5332738 27.2653463  8.4924998  2.7122101
#>  [925]  9.2515259  3.8583671  4.2157577  6.2658548 14.0797958  7.4159444
#>  [931]  9.7609228  8.0346544  3.5036893  2.0945071 12.6904863 16.1273045
#>  [937]  6.2529020  1.2391448  3.1514316  2.1694223  5.1917546  6.4981627
#>  [943]  8.5375092  7.5664611  3.5735580  8.1252777 20.5641209 26.1143502
#>  [949]  4.8539073  6.1024883 16.0461218  4.5859192 13.1924620  8.3382473
#>  [955]  6.4578784  5.1732512  9.5013729  5.1905745  4.1667544  1.4419098
#>  [961]  4.6698822  6.5533761  1.8018103 14.5102064  3.3720973  1.9432754
#>  [967] 23.8716738  1.0116011 11.9727269  4.5312847  9.2962958  8.8860352
#>  [973]  3.6406886  4.6785039  1.4048685  3.2803670  3.7238162 11.3305066
#>  [979] 21.1369453  5.0668491 11.2047647  9.6186099  4.9426852  9.7395696
#>  [985]  8.4555203  6.8014875  3.0596602  4.9772765 10.1445061  8.1310650
#>  [991]  3.1762242  4.0858726  5.7725717  9.3583916  6.5151102  3.8960148
#>  [997]  2.2524710  4.3570547  1.5841990  3.3298755
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 10
#>    harmonic explog   q90 pr_zero pr_count pr_evi  pr_zc pr_pareto count
#>       <dbl>  <dbl> <dbl>   <dbl>    <dbl>  <dbl>  <dbl>     <dbl> <dbl>
#>  1     2.57   2.60     4  0.348     0.625 0.0270 0.348     0.0270  1.54
#>  2     6.57   6.76    10  0.312     0.615 0.0730 0.312     0.0730  2.93
#>  3     3.50   3.59     7  0.147     0.835 0.0181 0.147     0.0181  2.66
#>  4    11.5   12.2     41  0.228     0.673 0.0993 0.228     0.0993  6.08
#>  5     8.49   8.99    15  0.204     0.725 0.0714 0.204     0.0714  4.40
#>  6     4.29   4.45     9  0.0995    0.885 0.0156 0.0995    0.0156  3.46
#>  7     8.27   8.61    15  0.275     0.640 0.0857 0.275     0.0857  3.74
#>  8    15.8   19.4     32  0.0780    0.858 0.0644 0.0780    0.0644 10.2 
#>  9     8.51   9.14    16  0.122     0.836 0.0420 0.122     0.0420  5.95
#> 10     3.20   3.24     5  0.330     0.637 0.0328 0.330     0.0328  1.88
#> # ℹ 990 more rows
#> # ℹ 1 more variable: pareto_alpha <dbl>
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 1,000 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     0     4    60
#>  2     1    10    91
#>  3     1     7    63
#>  4     3    41   152
#>  5     2    15   129
#>  6     2     9    64
#>  7     1    15   111
#>  8     7    32   468
#>  9     4    16   133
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
#>  1  0.0302 0.000742
#>  2  0.102  0.00757 
#>  3  0.0480 0.00340 
#>  4  0.245  0.0239  
#>  5  0.161  0.0171  
#>  6  0.0799 0.00467 
#>  7  0.141  0.0133  
#>  8  0.410  0.0362  
#>  9  0.217  0.0152  
#> 10  0.0400 0.00142 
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
