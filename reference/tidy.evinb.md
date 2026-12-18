# EVINB tidy function

EVINB tidy function

## Usage

``` r
# S3 method for class 'evinb'
tidy(
  x,
  component = c("all", "count", "evi", "pareto"),
  coef_type = c("original", "bootstrap_mean", "bootstrap_median"),
  standard_error = TRUE,
  p_value = c("bootstrapped", "approx", "none"),
  confint = c("none", "bootstrapped", "approx"),
  conf_level = 0.95,
  ci_type = c("percentile", "basic", "normal", "bc"),
  approx_t_value = TRUE,
  symmetric_bootstrap_p = TRUE,
  exclude_degenerate = TRUE,
  ...
)
```

## Arguments

- x:

  An evinb object

- component:

  Which component should be shown? One of `"count"`, `"evi"`, `"pareto"`
  or `"all"` (the default).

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

- ci_type:

  The bootstrap interval for `confint = "bootstrapped"`: `"percentile"`
  (the default), `"basic"`, `"normal"` or `"bc"`; see
  [`confint.evzinb`](confint.evzinb.md) for what each assumes.
  Bootstrapped p-values are unaffected. In the package's simulations
  (rounds 13j to 15b), percentile intervals undercovered the
  Pareto-shape and GPD-scale intercepts (about 0.83–0.89, against 90%
  intervals in 13j and 95% in 14–15b; for a gpd fit at \\n = 2000\\,
  about 96 extreme-value-state observations, 0.835 and 0.87), and
  `"normal"` came closer to nominal there (0.955 and 0.965); see
  [`evinf_family`](evinf_family.md), section "When to use `ev = "gpd"`".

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
data(sim_evinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5,
               boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                      max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
tidy(model)
#> # A tibble: 12 × 6
#>    y.level term        estimate std.error statistic p.value
#>    <fct>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#>  1 evi     (Intercept)   -3.19     0.253     -12.6      0.2
#>  2 evi     x1             0.710    0.105       6.75     0.2
#>  3 evi     x2             0.147    0.104       1.42     0.4
#>  4 evi     x3             0.549    0.268       2.05     0.2
#>  5 count   (Intercept)    1.12     0.0452     24.7      0.2
#>  6 count   x1             0.505    0.0174     29.1      0.2
#>  7 count   x2            -0.333    0.0356     -9.36     0.2
#>  8 count   x3             0.239    0.0591      4.05     0.2
#>  9 pareto  (Intercept)    1.08     0.145       7.49     0.2
#> 10 pareto  x1            -0.234    0.108      -2.16     0.2
#> 11 pareto  x2             0.417    0.0986      4.23     0.2
#> 12 pareto  x3            -0.258    0.182      -1.42     0.2
# }
```
