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
model <- evzinb(y~x1+x2+x3,data=sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
predict(model)
#>    [1]  2.4533138  6.4810757  3.3248312 11.4229457  8.3554500  4.0888974
#>    [7]  8.2092196 15.5887425  8.2754746  3.0704657 19.1961329  5.9472143
#>   [13]  6.4781455  2.4788052  8.3572824  6.8947513  5.0410909 10.4952886
#>   [19]  9.2616564  4.4143932  8.3763399  6.2676775  4.0415572  1.7624057
#>   [25]  9.6574158  8.3856932  5.0984628  2.4314019  6.5815530  8.2107564
#>   [31] 17.4624230  6.9185344  6.6914635  6.9230899  1.6357390  3.1935568
#>   [37]  5.6112998  3.6620446 10.5095687 11.0776605  3.7073324  5.6136782
#>   [43]  8.3804664  7.6228944  2.0222711  3.8331077  7.6827280 10.8425654
#>   [49]  5.9300021 11.6180311  5.6792364  2.9712858  6.8316828  1.3897275
#>   [55]  9.3043785 24.1954702  2.8359838  2.7814215  7.5184192  4.5016640
#>   [61] 31.1704219  5.4182354  5.5466530  8.0340558  4.0035465  7.5886348
#>   [67]  1.6472059 16.0106800  8.7417080 16.3052812  8.0928349  5.1734327
#>   [73] 10.2729039  2.4337472  1.4822532  6.5576164  4.9872351  9.8580592
#>   [79]  6.5926057  3.1968483  2.7298698  4.2673830 13.4286131  1.7279469
#>   [85]  6.4216874  9.4260015  6.8259129  4.0807814  4.9573688  5.1199681
#>   [91]  3.6895575 13.0132335  9.7191210  6.8946797 18.7208884 14.5439241
#>   [97]  2.3475816  4.0523299  3.7590030  4.8108027  4.4936981  8.6878100
#>  [103]  1.9189639  5.2042554  2.9204939 19.1236268  8.5095338  9.7412493
#>  [109]  5.7322475 11.2736823  3.0226046  2.9526214 10.1136805  4.1929671
#>  [115]  5.4316373  4.8247331  6.5138152  4.1963294  9.5258108  5.8698027
#>  [121]  5.1159204 17.0194881  4.6100164  4.5387141  3.3258433  8.9983142
#>  [127]  4.4972859  7.8639764  3.4707613  6.1510994  5.6111251  3.9187583
#>  [133]  7.4215822  3.6419308  8.0908926  1.4013552  4.8982035  5.3526495
#>  [139]  3.6766120  7.4985443  1.8713505 13.4238208  2.3209737  4.2402543
#>  [145]  1.9481805  4.7283450 18.9961936  4.9265797  1.7508156  1.9451887
#>  [151] 12.9891807  6.9706096  3.1825711  3.3811257  2.8846868  4.5311464
#>  [157] 12.5742225  4.7927337  2.9513261 24.1648101  6.7260851  5.1559664
#>  [163]  8.3966600 12.3156278  9.6609559 22.0088266  3.3138448  3.0983445
#>  [169]  7.8779765  8.4421291 19.5373131  5.3174557  5.3986117  3.2023805
#>  [175]  3.0226281  3.4634149  7.7402872 21.2967526 10.2181769 14.8963839
#>  [181]  1.3645629 12.7123549  8.3105929  3.1319839  5.3371891  2.7163630
#>  [187] 10.1718626  3.0080705  2.3055840  3.0870367  3.2401775  9.4922356
#>  [193]  5.3220683  5.9578271  3.4149556  2.5764733 16.7469467  3.9906084
#>  [199]  8.2323176  6.0991462  8.0630421  8.8580436 17.2907401  8.6001095
#>  [205]  1.4890776 17.2410498 10.7670141  9.9768355  6.0770507  7.6088740
#>  [211]  5.8300563  7.3010048  5.1926789  3.1581084  6.5121100 15.1582267
#>  [217]  2.9041508  2.2769005  5.7468572  4.1272309  1.8238757  3.2165328
#>  [223]  4.5273403  5.6215150  3.0686061 12.5419879  6.3657247  1.7554317
#>  [229]  3.0683569  8.2069003  2.6645839  1.0273198  4.3208739  7.0807863
#>  [235]  5.4852733  5.6531279  6.1790167  1.9941188 14.2688357  9.4093585
#>  [241]  6.8216462  5.4122104  7.0727567  4.8366424 17.9458458  2.1813801
#>  [247]  3.9255506  6.0285468  6.4868595 10.8746306  7.4121787  7.5442240
#>  [253]  2.7855291  2.9952180 12.3305061 15.2489274  0.9456385  6.3805457
#>  [259]  8.3146303  4.6862128  8.7108649  6.4157845  4.6417487 13.2556657
#>  [265] 13.8401370  5.3034178  3.0681587  2.4872293  6.5557049  2.9446442
#>  [271]  3.1623111  5.0043034  1.9088102 40.7479358  3.3474925 11.4578756
#>  [277]  1.0850589  6.2796912  2.0247288  8.0370903  8.0467468  3.0300847
#>  [283]  6.7999849  3.1712674  4.6626157  3.7795659  4.4069736  6.4809601
#>  [289]  7.1663745 12.0468350  2.8496816  8.7398081  7.3993962  1.4883872
#>  [295] 10.7387757  4.9323398  8.1788870 11.6119757  4.7459596  3.2929862
#>  [301]  7.2655913  1.8267862 27.3114085  6.8155763  9.2720864 16.8994282
#>  [307]  8.5469372 11.8393780  4.0565164  4.8850679  9.3995102  5.9321292
#>  [313]  3.2539096  2.9109012  4.4152856  9.1241215  3.4835550  3.3389130
#>  [319]  2.8800482  7.9042860 10.6557037 15.4446627  7.4632304  2.0946385
#>  [325]  5.6385176  6.7500574  4.6115155  8.8567851  5.8386282 12.1712518
#>  [331]  4.1754198  3.1048590  5.7101572 11.5670892  4.0128823  6.5989114
#>  [337] 15.2028960  3.8888189  5.5323138  4.9875698 16.0269671  3.7730223
#>  [343]  5.8498527  3.1919903  0.8579432  2.3315915 14.7780966  4.7558764
#>  [349]  7.4559469 26.4599571 22.8815397  9.2679990  5.5882922  3.5430931
#>  [355] 22.5393820 10.5582242  4.2279436  4.8933336  1.3697572  4.7651119
#>  [361]  1.2787935 13.0040694  6.1589480  6.1805881  2.9193249  7.4393135
#>  [367]  8.5362161 12.6432507  4.9547383  3.2059368  5.1815121  5.6336456
#>  [373]  2.2931695  3.7459915  2.7915288  4.2632670  3.9293974  4.1840628
#>  [379]  3.3924619 20.9335142 12.4192346 17.0030764  4.4490485  5.8071034
#>  [385]  8.1710477  6.7039709  1.5003775  6.6792599  1.6296014  2.9132671
#>  [391] 19.4735634 10.8512811 13.3549441  7.3061557  6.5204947  2.5242715
#>  [397] 22.0574440  6.2349380  4.3417267  6.6417489 10.5301005 13.7769096
#>  [403]  4.9799705  6.2115062  3.9655701  6.4539273  3.3443410  7.5967877
#>  [409] 15.4706665  3.4333898  4.5396610 10.1289542  9.8079514  3.8085843
#>  [415]  3.5736680  9.7179404  8.2397270  3.1203741  1.4523092 10.0976748
#>  [421]  9.0259221  2.7397420  3.0119645  1.0130471  7.9830813 12.4988578
#>  [427]  2.1984027  4.1054431  5.1198448  2.8200459  1.5516118  8.1403744
#>  [433]  1.1305977  5.8143846  5.6099036  3.9606323  5.1673691  6.8653879
#>  [439]  3.6811451  8.0566829  5.1158123 27.1633520  4.7615477 10.8809973
#>  [445]  6.7427186  1.5264613  2.5275342  6.9291198  7.6796142  1.7470740
#>  [451]  9.1860101  4.6789765  2.8301189  1.6870173  2.7469478  5.2001293
#>  [457]  5.8304588  0.9492717  3.2956732  4.7142281  5.4531085 23.4091856
#>  [463]  8.7535245  7.5017420  5.3637823  6.1133620  3.5468739  5.5179777
#>  [469] 17.9676285 16.3337366  3.9713375  3.2855988  9.4498079  7.0496637
#>  [475]  8.5820168  3.4198916  4.0501894  5.3634615 16.9646732  4.6893348
#>  [481]  4.1172397  3.6882724  4.9408185  3.5554027 25.2245714 27.6104607
#>  [487]  3.4893354  2.3412226  2.4413648  8.8285838  3.2609839 29.6922916
#>  [493]  4.2737018  3.9003220 32.0618272  3.3978492  5.8655105  2.6333254
#>  [499]  7.2289363  3.2859080  6.3103927  4.6044130  1.8326894  5.5362223
#>  [505]  7.4415839 18.9802582  1.6350040  2.9833262  9.2868869  2.0247211
#>  [511]  1.6623978  4.0477390  3.3515719  6.8554431  5.3693048  5.4253610
#>  [517]  5.4718706  4.7148861  5.6315320  6.6183369  6.4623046  7.7851665
#>  [523]  1.7196553  9.6176449  7.7016869  1.8209496  6.1967284  9.6506247
#>  [529] 11.3646943  5.5616640  3.2240026 11.9814685 13.5272555  4.3311383
#>  [535]  9.6439567  4.6696671  5.6539794 11.7055804  9.9469495  3.0438959
#>  [541]  3.1031703  8.8151693  6.5071753  6.2159813 15.7679645  4.3424453
#>  [547]  2.7907925  6.8904820  1.5862365  5.2086890  6.5058864  3.8877024
#>  [553]  1.7575304  3.3241451  9.9921034  2.6002510  1.2024863  7.2273192
#>  [559]  6.0726884  5.4450217  3.1134199  7.1067148 10.9494382  2.7568346
#>  [565]  5.4576067 19.4051534  4.2799520  5.8021988  2.4954849 12.6852485
#>  [571]  2.4312685 12.0316851 10.7326085  4.7610430 13.6393748 13.8855082
#>  [577]  7.9939069 14.1251643  1.4995242  2.0694840  3.9072702  6.3576707
#>  [583] 17.4778622 15.1724432  5.3224848  9.9343499  8.8109105  8.3805123
#>  [589]  5.2898929  4.3220055  6.4168341  4.9833945 15.9170692  2.9575957
#>  [595]  1.9044795  8.8828824  3.1737583  6.6064385 20.2383277  2.8353920
#>  [601]  3.4141544 17.3888696 11.1309331  9.1323537  4.2960651  2.9095532
#>  [607]  1.7256118  5.3524496 22.2332769  4.7517382  6.7582104 13.2859436
#>  [613]  4.9725613  3.8575681 21.1016779  2.6853304  4.1323846  1.8980817
#>  [619]  5.9873853  2.8446281  5.7730357  1.5070786 22.6628264 22.3040321
#>  [625] 10.8173769  4.8544336  8.8629463  6.2608475  8.4447388 16.0517372
#>  [631]  3.3758697  5.0344359  1.9184518  5.7924761  3.4925429  2.6831663
#>  [637]  5.7397852  9.4988444  3.6191595 11.8458610  0.8569647  3.4369416
#>  [643]  6.8040726  2.5957515  3.6247323  2.0836977  6.8846600  2.7326649
#>  [649]  2.3890673  3.5173336  4.7005855  3.0626963 22.0094120  3.5809055
#>  [655]  7.9797701  1.0273421  7.5365760 10.8806420  3.4949084  6.2040886
#>  [661]  8.0159927 13.0719568  4.5248239  2.3795919  3.1311442  5.1712545
#>  [667]  4.0866286  7.3334489  4.0290476 14.9095087  2.5666355  7.1387401
#>  [673]  6.1739734  2.1236407 11.1505529  1.8488761  3.6698147  2.2749730
#>  [679]  4.0640007  3.1430576 13.6231718  2.6928420  7.2854232  4.0809400
#>  [685]  2.2879239  5.0207433  5.0512194  8.9522277  9.6566537  3.5513145
#>  [691] 15.2141290  7.8131799  2.3169875  1.8614883  9.4490459  5.6130862
#>  [697]  2.5832147 14.1355255  8.5573753  6.6547391  3.4091385 15.8450212
#>  [703] 10.4424306  4.8190643  2.9701143  3.3172009  1.7794142  3.5783614
#>  [709] 20.9956251 17.6747089 14.5091553 11.3576800  3.3077875  1.5129824
#>  [715]  6.4694998  1.3069953  5.9303329 14.0802332  8.5291652 14.4708606
#>  [721]  8.0771256  3.7481194  9.7088453  6.3137613  4.0562278  9.8861333
#>  [727]  1.3201729 10.5652598  6.1469705  4.5506528  4.1212015  8.6950772
#>  [733]  3.1879459  3.1803738  8.0349982  5.6905386  7.2142069  7.3363554
#>  [739] 14.4640577  7.8476956  0.8507062  2.5467871  9.5523330  5.9080144
#>  [745]  3.4352721  3.0178134 15.2035320  3.4034704 14.3669858 13.9565056
#>  [751]  2.6812012  4.0686676  3.4997687 11.1967952  1.8222155  1.5774655
#>  [757] 29.8507624 14.3517372 18.4032666  2.4634753  4.4628272  8.9421641
#>  [763]  2.3890800  6.1491499  4.1501012 13.1577820  8.9884578 13.7378841
#>  [769]  6.9514585  3.2751974  9.3836968  2.6148530 13.4520276  9.0916475
#>  [775]  6.3078501  4.2019744  8.9784372  7.2838812  6.5403164 15.5091709
#>  [781]  5.4856702 18.5063677  4.5038420  5.7235711 15.9183941  1.8303570
#>  [787]  6.5603210  3.9506824  6.5985335  4.5216689  9.5667016 14.4436063
#>  [793] 12.8024457  9.2934496  6.3891473  2.6402646  6.1635334  1.5836153
#>  [799]  0.7567741 16.1709343  2.0162373  1.3343475 13.0852557  3.3442794
#>  [805]  4.9875306  4.4664693  6.6306017 10.4198678 11.8212664  1.4891972
#>  [811]  8.6794370  7.1772407 10.5843579  1.3132117  5.9147017 11.7157670
#>  [817] 11.0945711  2.3301685  2.5023323 10.0367475  3.8825187 10.7126089
#>  [823]  4.6021079  3.8999370  3.6202564  4.6383948  2.0377007 22.0197486
#>  [829]  2.9191426  8.1763506  5.8020014 23.3152294 16.6737161  3.8564959
#>  [835]  5.7555289 11.9040970 17.8524902  8.8955411  2.2258775  2.8456557
#>  [841] 14.1956914  1.7445775 33.9092719  5.0842729  2.8378877  4.0673980
#>  [847] 11.1639175  7.5454771  1.7698967  5.1088626  6.3695679  6.5288646
#>  [853]  2.0770926  0.9124864  6.2570054  3.4976833  3.5504755  2.9032301
#>  [859]  5.9531157  3.2767718  7.6395595 13.3467560  2.1885534  8.7182357
#>  [865]  5.6813662 14.2678229  5.6054746  1.7242818  8.5614724  4.3459983
#>  [871] 22.0499148  6.0335108  4.2270063  5.4222432  3.1613740  8.5074798
#>  [877]  9.3923324 16.3655792  8.9706047  4.1639621  2.9060360 11.3849254
#>  [883]  4.2088661 11.2674552 13.3479959 11.5762303  4.1726650 15.6974841
#>  [889]  3.5112159  5.2302891  9.7632292  5.4911205 11.1641418  5.4067714
#>  [895] 10.1331868  6.2172200  3.9233341  8.0716832  2.5904484  2.8203756
#>  [901]  2.0618863  7.4153908  6.7812062  2.2357396  6.5660300  6.5445606
#>  [907] 12.8784499  7.0885464 13.8622938  3.9303118  4.4876515  3.6727689
#>  [913]  2.3036486  6.7861999 12.6039119  6.8131678  7.1962183  6.9857287
#>  [919]  5.6486718 15.1010390  9.5188587 28.1558120  8.3645946  2.6112389
#>  [925]  9.1137399  3.6937858  4.0127893  6.0865400 13.9984736  7.1806170
#>  [931]  9.7679382  7.8797824  3.3679190  1.9514799 12.4152122 16.2733072
#>  [937]  6.1471417  1.1697922  3.0191098  2.0609168  4.9918042  6.3441256
#>  [943]  8.3571884  7.4456711  3.3929095  7.9458517 20.5924297 26.9309602
#>  [949]  4.6959205  5.9302329 16.0749709  4.4046379 12.9329919  8.1655845
#>  [955]  6.2113486  4.9964014  9.5307010  5.0420464  4.0611928  1.3598503
#>  [961]  4.4667301  6.4063069  1.6885899 14.6186245  3.1813879  1.8399318
#>  [967] 23.9302042  0.9474855 11.8614418  4.4264788  9.1714667  8.6982167
#>  [973]  3.4882273  4.4897199  1.2998007  3.1111420  3.5849448 11.1304555
#>  [979] 21.7099571  4.8826567 10.9921640  9.3393466  4.7254085  9.5035629
#>  [985]  8.2073325  6.6872626  2.9059180  4.8959541 10.1301784  8.1142613
#>  [991]  3.0350925  3.9491390  5.6176818  9.1985874  6.4135146  3.7303115
#>  [997]  2.1413475  4.1635640  1.4941086  3.1679959
predict(model, type='all', quantile = 0.9) # all available predicted values
#> # A tibble: 1,000 × 10
#>    harmonic explog   q90 pr_zero pr_count pr_evi  pr_zc pr_pareto count
#>       <dbl>  <dbl> <dbl>   <dbl>    <dbl>  <dbl>  <dbl>     <dbl> <dbl>
#>  1     2.45   2.48     4  0.310     0.666 0.0249 0.310     0.0249  1.46
#>  2     6.48   6.67    10  0.290     0.639 0.0717 0.290     0.0717  2.82
#>  3     3.32   3.40     6  0.113     0.872 0.0155 0.113     0.0155  2.55
#>  4    11.4   12.1     38  0.217     0.684 0.0985 0.217     0.0985  5.98
#>  5     8.36   8.84    14  0.179     0.752 0.0691 0.179     0.0691  4.29
#>  6     4.09   4.22     8  0.0719    0.915 0.0131 0.0719    0.0131  3.34
#>  7     8.21   8.54    15  0.255     0.660 0.0847 0.255     0.0847  3.63
#>  8    15.6   19.0     32  0.0623    0.877 0.0608 0.0623    0.0608 10.1 
#>  9     8.28   8.85    16  0.0997    0.862 0.0385 0.0997    0.0385  5.83
#> 10     3.07   3.11     5  0.296     0.674 0.0306 0.296     0.0306  1.79
#> # ℹ 990 more rows
#> # ℹ 1 more variable: pareto_alpha <dbl>
predict(model, type='quantile', quantile = c(.5, .9, .99)) # several quantiles (H.3)
#> # A tibble: 1,000 × 3
#>      q50   q90   q99
#>    <dbl> <dbl> <dbl>
#>  1     0     4    59
#>  2     1    10    91
#>  3     1     6    60
#>  4     3    38   152
#>  5     2    14   127
#>  6     2     8    58
#>  7     1    15   110
#>  8     7    32   441
#>  9     4    16   126
#> 10     0     5    63
#> # ℹ 990 more rows
# The full predictive distribution (H.2). The tail is heavy, so the default
# support reaches max_support for some rows: give a few rows and a support.
predict(model, newdata = sim_evzinb[1:3, ], type='distribution', support = 0:500)
#> # A tibble: 1,503 × 3
#>     .row     y    prob
#>    <int> <int>   <dbl>
#>  1     1     0 0.576  
#>  2     1     1 0.163  
#>  3     1     2 0.0974 
#>  4     1     3 0.0575 
#>  5     1     4 0.0338 
#>  6     1     5 0.0198 
#>  7     1     6 0.0116 
#>  8     1     7 0.00676
#>  9     1     8 0.00395
#> 10     1     9 0.00230
#> # ℹ 1,493 more rows
predict(model, type='exceedance', threshold = c(10, 100)) # exceedance probs (H.4)
#> # A tibble: 1,000 × 2
#>    p_ge_10 p_ge_100
#>      <dbl>    <dbl>
#>  1  0.0281 0.000681
#>  2  0.101  0.00743 
#>  3  0.0457 0.00293 
#>  4  0.244  0.0238  
#>  5  0.160  0.0166  
#>  6  0.0776 0.00392 
#>  7  0.141  0.0132  
#>  8  0.407  0.0343  
#>  9  0.215  0.0140  
#> 10  0.0378 0.00132 
#> # ℹ 990 more rows
predict(model, type='draws', n_draws = 100) # predictive draws (H.5)
#> # A tibble: 100,000 × 3
#>     .row .draw     y
#>    <int> <int> <dbl>
#>  1     1     1     2
#>  2     2     1     1
#>  3     3     1     2
#>  4     4     1     0
#>  5     5     1     1
#>  6     6     1     0
#>  7     7     1     1
#>  8     8     1     4
#>  9     9     1     5
#> 10    10     1     0
#> # ℹ 99,990 more rows
# }
```
