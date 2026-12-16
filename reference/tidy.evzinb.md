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
data(genevzinb2)
model <- evzinb(y~x1+x2+x3,data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
tidy(model)
#> # A tibble: 16 × 6
#>    y.level term        estimate std.error statistic p.value
#>    <fct>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#>  1 zero    (Intercept)   0.583     0.161      3.61    0.333
#>  2 zero    x1           -0.641     0.631     -1.02    0.667
#>  3 zero    x2            0.613     0.515      1.19    0.333
#>  4 zero    x3           -0.375     0.273     -1.38    0.333
#>  5 evi     (Intercept)  -1.52      0.130    -11.7     0.333
#>  6 evi     x1            1.01      0.0456    22.1     0.333
#>  7 evi     x2           -0.476     0.766     -0.622   0.667
#>  8 evi     x3            0.0793    0.180      0.441   1    
#>  9 count   (Intercept)   2.81      0.141     19.8     0.333
#> 10 count   x1            0.398     0.182      2.18    0.333
#> 11 count   x2            0.776     0.132      5.87    0.333
#> 12 count   x3            0.659     0.138      4.77    0.333
#> 13 pareto  (Intercept)   1.66      0.122     13.7     0.333
#> 14 pareto  x1           -0.459     0.932     -0.492   0.333
#> 15 pareto  x2            0.430     0.135      3.18    0.333
#> 16 pareto  x3           -0.381     1.55      -0.245   0.667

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
#> +-----------------------+---------+---------+
#> |                       | y.level | (1)     |
#> +=======================+=========+=========+
#> | (Intercept)           | zero    | 0.583   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.161) |
#> +-----------------------+---------+---------+
#> |                       | evi     | -1.518  |
#> +-----------------------+---------+---------+
#> |                       |         | (0.130) |
#> +-----------------------+---------+---------+
#> |                       | count   | 2.806   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.141) |
#> +-----------------------+---------+---------+
#> |                       | pareto  | 1.662   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.122) |
#> +-----------------------+---------+---------+
#> | x1                    | zero    | -0.641  |
#> +-----------------------+---------+---------+
#> |                       |         | (0.631) |
#> +-----------------------+---------+---------+
#> |                       | evi     | 1.009   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.046) |
#> +-----------------------+---------+---------+
#> |                       | count   | 0.398   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.182) |
#> +-----------------------+---------+---------+
#> |                       | pareto  | -0.459  |
#> +-----------------------+---------+---------+
#> |                       |         | (0.932) |
#> +-----------------------+---------+---------+
#> | x2                    | zero    | 0.613   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.515) |
#> +-----------------------+---------+---------+
#> |                       | evi     | -0.476  |
#> +-----------------------+---------+---------+
#> |                       |         | (0.766) |
#> +-----------------------+---------+---------+
#> |                       | count   | 0.776   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.132) |
#> +-----------------------+---------+---------+
#> |                       | pareto  | 0.430   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.135) |
#> +-----------------------+---------+---------+
#> | x3                    | zero    | -0.375  |
#> +-----------------------+---------+---------+
#> |                       |         | (0.273) |
#> +-----------------------+---------+---------+
#> |                       | evi     | 0.079   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.180) |
#> +-----------------------+---------+---------+
#> |                       | count   | 0.659   |
#> +-----------------------+---------+---------+
#> |                       |         | (0.138) |
#> +-----------------------+---------+---------+
#> |                       | pareto  | -0.381  |
#> +-----------------------+---------+---------+
#> |                       |         | (1.554) |
#> +-----------------------+---------+---------+
#> | Observations          |         | 100     |
#> +-----------------------+---------+---------+
#> | Parameters            |         | 18      |
#> +-----------------------+---------+---------+
#> | alpha_nb              |         | 1.05    |
#> +-----------------------+---------+---------+
#> | C_EV                  |         | 170     |
#> +-----------------------+---------+---------+
#> | Obs. above C_EV       |         | 12      |
#> +-----------------------+---------+---------+
#> | logLik                |         | -251.26 |
#> +-----------------------+---------+---------+
#> | AIC                   |         | 538.5   |
#> +-----------------------+---------+---------+
#> | BIC                   |         | 585.4   |
#> +-----------------------+---------+---------+
#> | Usable bootstraps     |         | 3       |
#> +-----------------------+---------+---------+
#> | Failed bootstraps     |         | 0       |
#> +-----------------------+---------+---------+
#> | Degenerate bootstraps |         | 2       |
#> +-----------------------+---------+---------+
#> | C_EV on boundary      |         | 0       |
#> +-----------------------+---------+---------+
#> | Converged             |         | TRUE    |
#> +-----------------------+---------+---------+
#> | C_EV profile settled  |         | TRUE    |
#> +-----------------------+---------+---------+ 
# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") takes about 30 s on hks
# without a parallel plan (see ?evinf_control); the ascent keeps this fast.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log,
                  data = hks, n_bootstraps = 2, multicore = FALSE,
                  control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [20, 1802]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
tidy(hks_mod)
#> # A tibble: 16 × 6
#>    y.level term           estimate std.error statistic p.value
#>    <fct>   <chr>             <dbl>     <dbl>     <dbl>   <dbl>
#>  1 zero    (Intercept)      6.47    0.248       26.0       0.5
#>  2 zero    troopLag        -0.0539  0.000175  -308.        0.5
#>  3 zero    lntpop          -0.494   0.0304     -16.2       0.5
#>  4 zero    brv_AllLag_log  -0.612   0.0541     -11.3       0.5
#>  5 evi     (Intercept)     -2.41    1.05        -2.30      0.5
#>  6 evi     troopLag        -0.0506  0.00525     -9.64      0.5
#>  7 evi     lntpop           0.0682  0.105        0.652     1  
#>  8 evi     brv_AllLag_log   0.0357  0.0136       2.62      1  
#>  9 count   (Intercept)      3.79    0.213       17.8       0.5
#> 10 count   troopLag         0.0137  0.00985      1.40      0.5
#> 11 count   lntpop          -0.101   0.0112      -9.05      0.5
#> 12 count   brv_AllLag_log   0.0907  0.0136       6.67      0.5
#> 13 pareto  (Intercept)      1.31    0.507        2.58      0.5
#> 14 pareto  troopLag        -0.102   0.0606      -1.68      0.5
#> 15 pareto  lntpop          -0.136   0.0556      -2.46      0.5
#> 16 pareto  brv_AllLag_log  -0.0254  0.0251      -1.01      1  
# }
```
