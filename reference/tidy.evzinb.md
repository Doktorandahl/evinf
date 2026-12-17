# EVZINB tidy function

EVZINB tidy function

## Usage

``` r
# S3 method for class 'evzinb'
tidy(
  x,
  component = c("all", "count", "zero", "evi", "pareto"),
  coef_type = c("original", "bootstrap_mean", "bootstrap_median"),
  standard_error = TRUE,
  p_value = c("bootstrapped", "approx", "none"),
  confint = c("none", "bootstrapped", "approx"),
  conf_level = 0.95,
  approx_t_value = TRUE,
  symmetric_bootstrap_p = TRUE,
  exclude_degenerate = TRUE,
  ...
)
```

## Arguments

- x:

  An evzinb object

- component:

  Which component should be shown? One of `"count"`, `"zi"`, `"evi"`,
  `"pareto"` or `"all"` (the default).

- coef_type:

  Type of coefficients. Original are the coefficient estimates from the
  non-bootstrapped version of the model. 'bootstrap_mean' are the mean
  coefficients across bootstraps, and 'bootstrap_median' are the median
  coefficients across bootstraps

- standard_error:

  Should bootstrapped standard errors be computed?

- p_value:

  What type of p_values should be computed? 'bootstrapped' are
  bootstrapped p_values through confidence interval inversion. 'approx'
  are p-values based on the t-value produced by dividing the coefficient
  with the standard error.

- confint:

  What type of confidence interval should be computed: `"none"`,
  `"bootstrapped"` (percentile interval from the bootstrap distribution)
  or `"approx"` (`estimate +/- qt() * std.error`).

- conf_level:

  Confidence level for the confidence interval

- approx_t_value:

  Should approximate t-values be returned

- symmetric_bootstrap_p:

  Should bootstrap p-values be computed as symmetric (leaving alpha/2
  percent in each tail)? FALSE gives non-symmetric, but narrower,
  intervals. TRUE corresponds most closely to conventional p-values.

- exclude_degenerate:

  Drop bootstrap replicates flagged degenerate (default TRUE); see the
  alpha_floor argument of evinf_control().

- ...:

  Other arguments passed to the tidy function

## Value

A tibble with one row per coefficient

## Details

When `x` was fitted with `bootstrap = FALSE`, standard errors, p-values,
t-values and confidence intervals are unavailable; the estimate column
is returned on its own and a message is emitted. Requesting bootstrapped
coefficients for such a model is an error.

A bootstrapped `p.value` is never reported below `1 / B`, where `B` is
the number of usable bootstrap replicates: with no draw crossing the
estimate, the true p-value could be anywhere in `[0, 1/B)`, so it is
floored at `1/B` rather than reported as exactly `0`.

With `component = "all"` the output has one row per coefficient *per
component* (a `y.level` column names the component). Like
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html), this
multi-component shape cannot be rendered by
[`modelsummary::modelsummary()`](https://modelsummary.com/man/modelsummary.html)
with its default arguments; pass `shape = term + y.level ~ model` so
each component becomes its own block of rows.

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y~x1+x2+x3,data=sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
tidy(model)
#> # A tibble: 16 × 6
#>    y.level term        estimate std.error statistic p.value
#>    <fct>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#>  1 zero    (Intercept)  -1.42      0.111    -12.9       0.2
#>  2 zero    x1            0.0897    0.183      0.489     0.8
#>  3 zero    x2            0.629     0.154      4.08      0.2
#>  4 zero    x3           -0.0827    0.159     -0.521     0.8
#>  5 evi     (Intercept)  -3.16      0.0818   -38.7       0.2
#>  6 evi     x1            0.729     0.122      5.98      0.2
#>  7 evi     x2            0.293     0.159      1.85      0.2
#>  8 evi     x3            0.516     0.103      5.01      0.2
#>  9 count   (Intercept)   1.06      0.0588    18.1       0.2
#> 10 count   x1            0.497     0.0827     6.02      0.2
#> 11 count   x2           -0.331     0.0506    -6.55      0.2
#> 12 count   x3            0.250     0.0435     5.75      0.2
#> 13 pareto  (Intercept)   1.03      0.202      5.08      0.2
#> 14 pareto  x1           -0.248     0.0568    -4.37      0.2
#> 15 pareto  x2            0.408     0.107      3.82      0.2
#> 16 pareto  x3           -0.251     0.226     -1.11      0.2

# multi-component table with modelsummary
if (requireNamespace("modelsummary", quietly = TRUE) &&
    requireNamespace("broom", quietly = TRUE)) {
  modelsummary::modelsummary(
    model,
    shape = term + y.level ~ model,
    gof_map = gof_map_evinf()
  )
}
#> 
#> +-----------------------+---------+----------+
#> |                       | y.level | (1)      |
#> +=======================+=========+==========+
#> | (Intercept)           | zero    | -1.424   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.111)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | -3.163   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.082)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 1.064    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.059)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | 1.028    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.202)  |
#> +-----------------------+---------+----------+
#> | x1                    | zero    | 0.090    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.183)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.729    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.122)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 0.497    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.083)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | -0.248   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.057)  |
#> +-----------------------+---------+----------+
#> | x2                    | zero    | 0.629    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.154)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.293    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.159)  |
#> +-----------------------+---------+----------+
#> |                       | count   | -0.331   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.051)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | 0.408    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.107)  |
#> +-----------------------+---------+----------+
#> | x3                    | zero    | -0.083   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.159)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.516    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.103)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 0.250    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.044)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | -0.251   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.226)  |
#> +-----------------------+---------+----------+
#> | Observations          |         | 1000     |
#> +-----------------------+---------+----------+
#> | Parameters            |         | 18       |
#> +-----------------------+---------+----------+
#> | alpha_nb              |         | 0.94     |
#> +-----------------------+---------+----------+
#> | C_EV                  |         | 50       |
#> +-----------------------+---------+----------+
#> | Obs. above C_EV       |         | 54       |
#> +-----------------------+---------+----------+
#> | logLik                |         | -2430.72 |
#> +-----------------------+---------+----------+
#> | AIC                   |         | 4897.4   |
#> +-----------------------+---------+----------+
#> | BIC                   |         | 4985.8   |
#> +-----------------------+---------+----------+
#> | Usable bootstraps     |         | 5        |
#> +-----------------------+---------+----------+
#> | Failed bootstraps     |         | 0        |
#> +-----------------------+---------+----------+
#> | Degenerate bootstraps |         | 0        |
#> +-----------------------+---------+----------+
#> | C_EV on boundary      |         | 0        |
#> +-----------------------+---------+----------+
#> | Converged             |         | TRUE     |
#> +-----------------------+---------+----------+
#> | C_EV profile settled  |         | TRUE     |
#> +-----------------------+---------+----------+ 
# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") takes about 30 s on hks
# without a parallel plan (see ?evinf_control); the ascent keeps this fast.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log,
                  data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
                  control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [20, 1802]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
tidy(hks_mod)
#> # A tibble: 16 × 6
#>    y.level term           estimate std.error statistic p.value
#>    <fct>   <chr>             <dbl>     <dbl>     <dbl>   <dbl>
#>  1 zero    (Intercept)      6.47     0.0968     66.8       0.5
#>  2 zero    troopLag        -0.0539   0.0245     -2.20      0.5
#>  3 zero    lntpop          -0.494    0.0124    -39.9       0.5
#>  4 zero    brv_AllLag_log  -0.612    0.00722   -84.7       0.5
#>  5 evi     (Intercept)     -2.41     1.63       -1.48      0.5
#>  6 evi     troopLag        -0.0506   0.0336     -1.51      0.5
#>  7 evi     lntpop           0.0682   0.153       0.446     1  
#>  8 evi     brv_AllLag_log   0.0357   0.0279      1.28      0.5
#>  9 count   (Intercept)      3.79     0.146      26.0       0.5
#> 10 count   troopLag         0.0137   0.0219      0.627     1  
#> 11 count   lntpop          -0.101    0.0114     -8.86      0.5
#> 12 count   brv_AllLag_log   0.0907   0.0155      5.84      0.5
#> 13 pareto  (Intercept)      1.31     0.370       3.54      0.5
#> 14 pareto  troopLag        -0.102    0.0528     -1.93      0.5
#> 15 pareto  lntpop          -0.136    0.0359     -3.81      0.5
#> 16 pareto  brv_AllLag_log  -0.0254   0.0246     -1.03      0.5
# }
```
