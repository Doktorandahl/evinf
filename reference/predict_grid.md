# Build a prediction grid and evaluate a model over it

Varies one covariate over a range (or set of values) while holding the
others at representative values, and returns the model predictions in
long form - the raw material for an effect plot.

## Usage

``` r
predict_grid(
  object,
  variable,
  values = NULL,
  n = 50,
  at = list(),
  fixed = c("mean", "median"),
  type = c("states", "harmonic", "explog", "quantile", "counts", "pareto_alpha"),
  quantile = NULL,
  confint = FALSE,
  conf_level = 0.9,
  clamp_alpha_pl = FALSE
)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` model.

- variable:

  Name of the covariate to vary.

- values:

  Optional explicit values for `variable`; otherwise an evenly spaced
  sequence (numeric) or all levels (factor).

- n:

  Number of grid points for a numeric `variable`.

- at:

  Named list of values at which to hold specific other covariates.

- fixed:

  How to hold the remaining numeric covariates: `"mean"` or `"median"`.

- type:

  Prediction type: `"states"`, `"harmonic"`, `"explog"`, `"quantile"`,
  `"counts"` or `"pareto_alpha"`.

- quantile:

  Quantile for `type = "quantile"`.

- confint:

  Add bootstrap confidence intervals (not for `"states"`).

- conf_level:

  Confidence level.

- clamp_alpha_pl:

  (round11 A4) `type = "explog"` only; forwarded to
  [`predict()`](https://rdrr.io/r/stats/predict.html). See
  [`?predict.evzinb`](predict.evzinb.md).

## Value

A tibble with columns `variable`, `value`, `type`, `estimate`,
`conf.low`, `conf.high` (the last two `NA` when `confint = FALSE`).

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
predict_grid(model, "x1", type = "harmonic")
#> # A tibble: 50 × 6
#>    variable value type     estimate conf.low conf.high
#>    <chr>    <dbl> <chr>       <dbl>    <dbl>     <dbl>
#>  1 x1       -3.01 harmonic    0.934       NA        NA
#>  2 x1       -2.87 harmonic    1.01        NA        NA
#>  3 x1       -2.73 harmonic    1.10        NA        NA
#>  4 x1       -2.59 harmonic    1.19        NA        NA
#>  5 x1       -2.45 harmonic    1.29        NA        NA
#>  6 x1       -2.31 harmonic    1.39        NA        NA
#>  7 x1       -2.17 harmonic    1.51        NA        NA
#>  8 x1       -2.03 harmonic    1.64        NA        NA
#>  9 x1       -1.89 harmonic    1.78        NA        NA
#> 10 x1       -1.76 harmonic    1.93        NA        NA
#> # ℹ 40 more rows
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
predict_grid(hks_mod, "troopLag", type = "states")
#> # A tibble: 150 × 6
#>    variable value type     estimate conf.low conf.high
#>    <chr>    <dbl> <chr>       <dbl>    <dbl>     <dbl>
#>  1 troopLag 0     pr_zero    0.770        NA        NA
#>  2 troopLag 0     pr_count   0.196        NA        NA
#>  3 troopLag 0     pr_evi     0.0341       NA        NA
#>  4 troopLag 0.596 pr_zero    0.765        NA        NA
#>  5 troopLag 0.596 pr_count   0.201        NA        NA
#>  6 troopLag 0.596 pr_evi     0.0340       NA        NA
#>  7 troopLag 1.19  pr_zero    0.760        NA        NA
#>  8 troopLag 1.19  pr_count   0.206        NA        NA
#>  9 troopLag 1.19  pr_evi     0.0338       NA        NA
#> 10 troopLag 1.79  pr_zero    0.755        NA        NA
#> # ℹ 140 more rows
# }
```
