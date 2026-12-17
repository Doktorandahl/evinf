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
model <- evinb(y~x1+x2+x3,data=sim_evinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
predict(model)
#>    [1]  3.0597875  8.0856811  3.8112205 13.9320883  9.9683342  4.6362444
#>    [7] 10.1039249 18.5385547  9.6533988  3.8144435 22.9212433  7.0487768
#>   [13]  7.4691926  2.7600230 10.2148155  8.1331488  5.8852483 12.3007629
#>   [19] 10.8597590  6.2403533  9.9675259  7.8124785  4.9833719  2.0607633
#>   [25] 11.6437719  9.7965530  5.8956655  2.8717075  7.6196209  9.9584804
#>   [31] 20.8439487  8.1238519  7.8304303  8.1572318  1.9772435  3.8346897
#>   [37]  6.5712633  4.5297284 13.9276191 13.2671585  4.4734869  6.6716044
#>   [43]  9.8233944  8.9236315  2.7216199  4.6299940  9.4037175 13.0370663
#>   [49]  7.1169400 13.9873940  6.7879825  3.5210215  7.9623675  1.9737198
#>   [55] 11.7147602 28.9238255  3.5774307  3.1931116  9.9570704  5.2694613
#>   [61] 37.1428583  6.8594246  7.0920980  9.4195640  4.5590906  8.7534390
#>   [67]  1.8858712 18.8651010 10.2693597 19.8796372  9.9838035  5.9777002
#>   [73] 12.2507932  2.8730486  1.9224780  7.6426380  5.6970557 11.5335593
#>   [79]  7.9610674  3.7514152  3.3255892  5.0299963 16.3317051  2.0189430
#>   [85]  7.6913703 11.1215478  8.8834632  4.7631272  6.0985362  6.1361274
#>   [91]  4.7987763 16.0523265 11.5935769  8.2601818 22.4680457 17.2543663
#>   [97]  2.9672214  4.9611801  4.3004700  5.7134191  5.2982238 10.1719115
#>  [103]  2.4520341  6.1420687  3.4531358 23.2711882  9.9753855 11.4375435
#>  [109]  6.8286437 14.0163317  3.5604595  3.5897539 12.3900767  4.9925421
#>  [115]  6.2439904  5.8066404  7.5867426  4.8928641 11.3466580  6.7348684
#>  [121]  5.9938414 20.3304425  5.3520053  5.2896226  4.2297984 10.5172824
#>  [127]  5.2943043  9.0004376  4.0033218  7.1842387  7.2321038  4.5029630
#>  [133]  8.6917005  4.1182867  9.6781086  1.7201990  5.6356207  6.2338995
#>  [139]  4.5898823  8.7843915  2.1843626 16.3235647  2.6059467  5.2576599
#>  [145]  2.3540275  5.4786862 22.5710646  5.7807069  2.1117206  2.2157769
#>  [151] 15.3528141  8.2312504  3.8941662  3.8514269  3.3079889  5.1800831
#>  [157] 15.1400701  5.5993665  3.4050070 28.8206278  7.8862076  6.2853919
#>  [163] 10.1465070 14.7152943 11.1367694 26.0930970  4.0570645  3.5472179
#>  [169]  9.1878120  9.9597627 23.4080753  6.2313787  6.5876044  4.1820073
#>  [175]  3.7503090  4.4108701  9.1949358 26.3683628 12.0301236 17.8581094
#>  [181]  1.8727077 15.2555508  9.8245648  3.5735905  6.6245880  3.8024768
#>  [187] 12.5127203  3.4992974  3.1882975  3.5395865  4.0759578 11.2348715
#>  [193]  6.1371656  7.6938548  3.8392880  2.9804480 20.1569426  4.6029440
#>  [199]  9.5465258  7.1048824  9.3552023 12.5490946 20.4048072  9.9840378
#>  [205]  1.7264660 21.9056713 12.8318954 11.8688952  7.3838499  9.7647076
#>  [211]  6.6943449  9.2812774  6.1395828  3.6233684  8.4677654 18.9550635
#>  [217]  3.6879945  2.6268673  7.1490652  4.9496186  2.0769874  4.3200806
#>  [223]  5.3247846  6.6124582  3.6146357 15.4438244  7.4179286  2.0287426
#>  [229]  4.7117299  9.7493015  3.0863091  1.1795331  5.1185304  8.3468753
#>  [235]  6.3462365  6.9015695  7.4234753  2.3678271 17.0515838 11.0032991
#>  [241]  8.1963990  8.1750595  8.1865506  5.5617652 21.3907801  2.4716069
#>  [247]  4.9192732  7.0879440  7.6249799 12.7633761  8.8154939  9.4002803
#>  [253]  4.0000135  3.8207780 14.6055107 18.1851365  1.1086412  7.6309157
#>  [259]  9.9848029  5.3725120 10.3443006  7.4551367  5.3631127 15.7427280
#>  [265] 16.5539371  6.3165144  3.7176426  2.8565409  7.6300702  3.7277430
#>  [271]  3.9307715  6.1698301  2.4944034 48.0936018  4.6883233 14.6033847
#>  [277]  1.2576260  7.7499552  2.3591110  9.6230515  9.3331644  3.6952739
#>  [283]  9.9107193  4.2554308  5.4902579  4.3859651  5.1823622  8.3312387
#>  [289]  9.2496926 14.6420125  3.5649850 10.4102346  8.9393395  1.8349503
#>  [295] 19.8060436  5.8533567  9.6421237 14.1280840  5.5609823  3.9983591
#>  [301]  8.8516484  2.2921231 32.5557988  7.9094481 12.5493643 20.4553178
#>  [307] 10.0222011 13.9922059  4.6711733  5.9787682 11.1495090  7.5181111
#>  [313]  3.8687353  3.4433645  5.2330711 10.8843803  4.0809629  4.2132146
#>  [319]  3.2520135  9.8971002 12.7252818 19.0882112  8.9395905  2.3425237
#>  [325]  6.8322685  7.9282995  5.6953769 10.4068688  6.6901480 14.4144175
#>  [331]  4.8533058  3.5250889  6.6897355 13.7479353  4.6811395  8.0173840
#>  [337] 18.0644822  4.7817795  6.5137256  5.8484784 19.0790405  4.3574868
#>  [343]  6.8615037  3.9261557  1.0579342  2.8306564 17.5514689  5.5155096
#>  [349]  8.9205032 31.5698882 27.4093432 11.4250600  6.6838739  4.3053323
#>  [355] 26.9199881 12.5436187  4.8248405  5.6748073  1.5913260  5.5240280
#>  [361]  1.4229739 15.3178541  7.1025607  7.1791571  3.8803147  8.7541608
#>  [367]  9.9869467 14.9481205  5.7918890  3.6755103  6.1377581  6.6541985
#>  [373]  2.7973128  4.5891428  3.3708624  5.1043501  4.9655908  4.9408591
#>  [379]  4.2062345 25.0966892 14.7359794 20.2448876  5.1241498  6.7776205
#>  [385] 10.1105764  7.9259625  1.6940187  7.7976666  1.9945921  3.3889726
#>  [391] 23.2338631 12.8803302 16.0812057  8.9777762  7.6965549  2.9641815
#>  [397] 26.3237172  7.6114050  5.0899839  8.2687015 13.7987841 16.8045199
#>  [403]  5.8042957  7.2260230  4.6025631  7.5020518  4.0033194  8.8268055
#>  [409] 18.2239108  3.9597727  5.5875982 12.1544178 11.6526088  4.5473032
#>  [415]  4.1638134 11.5777921  9.9400137  3.9065598  1.8050014 13.2633561
#>  [421] 11.5153331  3.2557758  4.0998283  1.3459267 10.1935874 15.0146367
#>  [427]  2.4802852  4.8189607  5.9399405  3.3451133  1.7576396 10.0851544
#>  [433]  1.5394016  7.1561174  6.9578509  4.6911048  7.5168005  8.1163270
#>  [439]  4.5996626 10.5340487  6.0389330 32.4080747  5.5926107 13.2317345
#>  [445]  7.8141320  1.6757009  3.0139747  7.8526128  9.1908719  1.9703055
#>  [451] 10.8582102  5.4918650  3.3254011  1.9719011  3.1768099  6.0848411
#>  [457]  7.0396816  1.1738084  3.9157940  6.2228972  6.3744687 28.5706456
#>  [463] 10.7978272  8.8117904  6.2374378  8.1970105  4.0774577  6.9471001
#>  [469] 21.5149747 19.4351908  4.5100861  3.7127755 11.0290523  8.2437048
#>  [475] 10.9344797  3.9137591  5.4733827  6.3507097 20.2022969  5.5135948
#>  [481]  4.7816957  4.2432208  5.8081944  4.2071813 30.9334159 33.4513502
#>  [487]  4.2821410  2.7461846  2.7500992 10.6888699  3.8304049 35.3024323
#>  [493]  4.9459456  4.9196510 40.5763522  3.9548523  6.9115920  3.3298012
#>  [499]  8.4025394  3.7615581  7.7304140  5.3191779  2.2249829  6.4256982
#>  [505]  9.1702666 22.7568229  1.9782484  3.8103908 11.1521105  2.4226395
#>  [511]  1.8274470  4.6893794  3.8124363  8.1722079  6.3142131  6.4122389
#>  [517]  6.4097379  5.9106532  6.6078546  9.2324191  7.4258777  9.3634338
#>  [523]  2.3606286 11.2958795  9.0160873  2.0813437  7.3399776 11.5445710
#>  [529] 13.4961851  7.4844777  3.7471926 15.1222616 15.9328471  5.3390391
#>  [535] 12.6980875  5.4091247  6.6913473 15.5461652 11.9036012  3.7923063
#>  [541]  3.7510784 10.4685966  7.7096592  7.1724085 18.5434375  5.1432034
#>  [547]  3.3086994  8.1249738  1.8373096  6.3423085  7.6966271  4.6048142
#>  [553]  2.1983423  3.9676793 12.5933011  3.1103283  1.4815516  8.7066251
#>  [559]  7.0376684  6.3405895  3.6283531  8.3725718 13.0607671  3.3367647
#>  [565]  6.3215969 23.2233827  5.7681702  6.9443413  3.0928968 15.1292940
#>  [571]  2.8500218 14.0339330 12.9963454  5.6723395 16.1862304 16.5339420
#>  [577] 10.2211969 17.4764513  1.7135907  2.4457503  4.4337574  7.9631390
#>  [583] 20.6263409 17.9763795  6.5639620 12.5623426 10.2716773 10.2046863
#>  [589]  6.3982397  5.0462858  7.4885378  5.7785448 19.2229350  3.6161373
#>  [595]  2.1168583 10.4134444  4.0391700  7.6581929 24.3247156  3.3268391
#>  [601]  4.0838868 20.9292667 13.1528355 11.0175088  5.0581652  3.4894882
#>  [607]  2.0231451  6.4679424 26.9269191  5.7517086  8.2520897 15.6983108
#>  [613]  5.9450987  4.3751979 25.8767008  3.4128481  4.8188337  2.1457075
#>  [619]  7.0499331  3.7253422  6.8262410  1.7490284 27.0500607 26.6270210
#>  [625] 12.9085494  5.5353234 11.2548184  7.3394057  9.8054645 19.3027129
#>  [631]  3.8904816  5.7334023  2.6221077  6.7072453  3.9459103  3.2063356
#>  [637]  7.2828793 11.2906711  4.2363393 13.9978704  1.0229671  4.1055634
#>  [643]  8.1857266  3.1527562  4.5260588  2.3664702  8.4413301  3.0794199
#>  [649]  3.3889670  4.2351104  5.5755593  3.5389965 26.3514530  4.0663659
#>  [655]  9.5078331  1.1719898  8.8531651 12.8567584  3.9455425  7.6282729
#>  [661]  9.6385092 15.6255090  5.2291735  2.8078946  3.5217634  5.9281844
#>  [667]  4.6381879  8.6935611  4.9694628 18.7192577  2.9453658  9.4524760
#>  [673]  7.1450269  2.4299251 13.1933895  2.1579125  4.1394312  2.8423317
#>  [679]  5.1836454  3.7924993 16.3364030  3.2693349  8.7938799  5.0976855
#>  [685]  2.6872960  5.9502466  5.7208982 10.6061419 12.3685711  4.1375419
#>  [691] 18.0768191  9.1331576  2.6190472  2.5673072 11.2341011  6.5620042
#>  [697]  2.8471440 16.7561523 10.8478214  7.7496636  4.3444103 19.0083848
#>  [703] 12.2055680  6.6882114  3.3764594  3.7981628  2.0693072  4.2020398
#>  [709] 25.1066695 20.8961163 18.7697365 13.4637037  4.0673241  1.9613988
#>  [715]  7.5346256  1.4669906  6.7678560 19.1734736 10.0195287 17.2733319
#>  [721]  9.3988088  4.4891977 13.2157582  7.5153781  4.6851885 11.5806282
#>  [727]  1.6652737 12.9846222  7.3366503  5.6512648  5.1379364 10.3153730
#>  [733]  3.6196892  3.8357209  9.8198984  6.6304889 12.1000268  8.3647193
#>  [739] 17.3850486  9.8625779  1.0571497  3.0500700 11.5902022  7.3612649
#>  [745]  4.0664675  3.4847840 18.0801953  4.1861207 17.2165752 16.7463637
#>  [751]  3.1115340  4.7478272  3.9242324 13.2997884  2.1737486  1.8877996
#>  [757] 35.6483437 17.0771070 22.0290833  3.0394824  5.2950988 11.0148378
#>  [763]  2.7364975  7.3106270  5.1940376 15.8073130 11.1107960 16.9034755
#>  [769]  8.0256351  3.8326765 10.8973150  2.9861930 16.0057589 11.5060958
#>  [775]  7.5257675  4.8401466 10.7553591  8.6910068  7.5963541 18.4700715
#>  [781]  6.3138236 22.0850816  5.2067637  6.8258818 18.9345266  2.1668112
#>  [787]  7.6947174  4.7360659  7.9473095  5.2438618 11.1715370 17.0056567
#>  [793] 15.0836552 11.9427732  7.4904551  3.4443819  7.1056978  2.0083377
#>  [799]  0.9077563 19.2587569  2.4263128  1.5759501 15.6616337  4.3674687
#>  [805]  5.8137691  6.0373546  7.6882077 13.3587589 14.0375672  1.7436935
#>  [811] 10.3248676  8.5668536 12.6401265  1.5328764  6.9842099 15.5240780
#>  [817] 13.3317428  2.6851563  2.8703800 11.8941375  4.6297814 13.4085096
#>  [823]  5.7065949  4.8792630  4.8694022  5.5962527  2.3839310 28.5474633
#>  [829]  3.3638786  9.5661876  6.7225106 27.8133792 19.8504094  4.8449881
#>  [835]  6.7414488 15.0532172 25.5726021 10.5151622  2.6357820  3.2736716
#>  [841] 22.3552609  1.9535523 41.5930077  6.1945469  3.4994264  5.1069110
#>  [847] 13.6778488  9.1674598  1.9923864  6.2099956  7.5240476 10.2447683
#>  [853]  2.5044357  1.0831524  7.1280629  3.9735565  4.0670149  3.3405860
#>  [859]  6.9379677  3.9801435  9.0987994 15.9339799  2.7320422 10.1269727
#>  [865]  6.7603538 17.7589564  6.9432445  1.9807691 10.1052124  5.1175924
#>  [871] 26.3421921  7.1076971  4.8270387  6.3486291  3.7542003 10.0201493
#>  [877] 11.0252787 19.4818816 10.6089514  5.4077161  3.3466289 13.4907078
#>  [883]  6.4188067 13.2432299 16.0953810 14.4763933  4.8163243 19.9541175
#>  [889]  4.2105381  6.2419960 11.4693641  6.5325573 13.3528571  6.2503724
#>  [895] 12.1701906  7.5037308  4.5615994 10.1724730  2.8457766  3.4315883
#>  [901]  2.3518899  8.8834081  8.4940669  2.6201284  7.8891788  7.4527124
#>  [907] 15.2428308  8.6615998 16.4305424  4.5659682  5.3955726  4.2819888
#>  [913]  2.6150781  7.8453647 15.4245288  7.8464177  8.3933349  8.3397909
#>  [919]  6.5563989 18.1971997 11.7886138 33.6593834  9.9999255  3.2835408
#>  [925] 10.8433926  4.3352481  4.5194815  7.1928672 16.6357156  8.3476500
#>  [931] 12.2147737  9.4620467  4.1787871  2.1771836 14.4632875 19.8402355
#>  [937]  7.5682589  1.6869873  3.7179155  2.5412694  5.8225312  7.7107890
#>  [943]  9.9031989  8.9676051  3.8631338  9.4295024 24.6093645 32.2531498
#>  [949]  5.5887623  7.0996278 19.1578596  5.1784745 15.2920671  9.6652137
#>  [955]  7.1246691  5.9399914 12.7459106  6.2206025  5.1415750  1.6325867
#>  [961]  5.1830526  7.6667884  1.8559640 18.5866939  3.6222547  2.2412664
#>  [967] 28.7528175  1.1492759 14.0900532  5.5940905 10.9386824 10.2748635
#>  [973]  4.1205703  5.2449899  1.4399688  3.5575441  5.3452921 13.1443957
#>  [979] 26.5209621  5.7605385 12.9704962 10.9383346  5.4004127 11.1002829
#>  [985]  9.5358634  8.1306949  3.3801991  6.6181202 12.4036772 10.6930204
#>  [991]  3.6490268  4.7650604  6.8502582 10.9421306  7.8961622  4.4036325
#>  [997]  2.6381698  4.8108779  1.8171424  3.6841874
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 8
#>    harmonic explog   q90 pr_count pr_evi pr_pareto count pareto_alpha
#>       <dbl>  <dbl> <dbl>    <dbl>  <dbl>     <dbl> <dbl>        <dbl>
#>  1     3.06   3.08     4    0.973 0.0268    0.0268  1.52        5.71 
#>  2     8.09   8.27    12    0.916 0.0843    0.0843  2.94        3.58 
#>  3     3.81   3.89     7    0.983 0.0170    0.0170  2.67        2.56 
#>  4    13.9   14.6     53    0.885 0.115     0.115   6.37        2.27 
#>  5     9.97  10.4     17    0.919 0.0807    0.0807  4.47        2.22 
#>  6     4.64   4.78     9    0.985 0.0153    0.0153  3.51        1.82 
#>  7    10.1   10.4     30    0.900 0.0998    0.0998  3.79        2.93 
#>  8    18.5   22.7     38    0.919 0.0814    0.0814 10.6         0.866
#>  9     9.65  10.2     17    0.954 0.0457    0.0457  6.18        1.56 
#> 10     3.81   3.85     5    0.967 0.0333    0.0333  1.88        4.99 
#> # ℹ 990 more rows
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 1,000 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     1     4    59
#>  2     2    12    90
#>  3     2     7    61
#>  4     6    53   146
#>  5     4    17   128
#>  6     3     9    63
#>  7     3    30   109
#>  8     9    38   562
#>  9     5    17   132
#> 10     1     5    63
#> # ℹ 990 more rows
# The full predictive distribution (H.2). The tail is heavy, so the default
# support reaches max_support for some rows: give a few rows and a support.
predict(model, newdata = sim_evinb[1:3, ], type='distribution', support = 0:500)
#> # A tibble: 1,503 × 3
#>     .row     y    prob
#>    <int> <int>   <dbl>
#>  1     1     0 0.351  
#>  2     1     1 0.251  
#>  3     1     2 0.157  
#>  4     1     3 0.0927 
#>  5     1     4 0.0535 
#>  6     1     5 0.0303 
#>  7     1     6 0.0170 
#>  8     1     7 0.00948
#>  9     1     8 0.00525
#> 10     1     9 0.00289
#> # ℹ 1,493 more rows
predict(model, type='exceedance', threshold = c(10, 100)) # exceedance probs (H.4)
#> # A tibble: 1,000 × 2
#>    p_ge_10 p_ge_100
#>      <dbl>    <dbl>
#>  1  0.0303 0.000513
#>  2  0.122  0.00707 
#>  3  0.0476 0.00289 
#>  4  0.318  0.0239  
#>  5  0.191  0.0174  
#>  6  0.0821 0.00433 
#>  7  0.174  0.0131  
#>  8  0.478  0.0447  
#>  9  0.255  0.0155  
#> 10  0.0418 0.00105 
#> # ℹ 990 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 100,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1     0
#>  2     2     1    10
#>  3     3     1     1
#>  4     4     1     2
#>  5     5     1     1
#>  6     6     1     1
#>  7     7     1     1
#>  8     8     1    16
#>  9     9     1     6
#> 10    10     1     0
#> # ℹ 99,990 more rows
# }
```
