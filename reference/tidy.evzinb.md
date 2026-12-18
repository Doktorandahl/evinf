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
  ci_type = c("percentile", "basic", "normal", "bc"),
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
  `"pareto"` or `"all"` (the default), and `"scale"` (the EV-state
  scale, \\\log(\kappa / C\_{EV})\\) for an `evinf_family(ev = "gpd")`
  fit.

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
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
tidy(model)
#> # A tibble: 16 × 6
#>    y.level term        estimate std.error statistic p.value
#>    <fct>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#>  1 zero    (Intercept)  -1.22      0.103    -11.9       0.2
#>  2 zero    x1            0.0143    0.0787     0.182     0.2
#>  3 zero    x2            0.571     0.0703     8.12      0.2
#>  4 zero    x3           -0.0908    0.182     -0.499     0.2
#>  5 evi     (Intercept)  -3.04      0.319     -9.52      0.2
#>  6 evi     x1            0.667     0.141      4.72      0.2
#>  7 evi     x2            0.274     0.142      1.93      0.4
#>  8 evi     x3            0.478     0.292      1.64      0.2
#>  9 count   (Intercept)   1.10      0.0319    34.6       0.2
#> 10 count   x1            0.484     0.0202    23.9       0.2
#> 11 count   x2           -0.324     0.0329    -9.83      0.2
#> 12 count   x3            0.244     0.0495     4.93      0.2
#> 13 pareto  (Intercept)   1.01      0.136      7.40      0.2
#> 14 pareto  x1           -0.244     0.105     -2.32      0.2
#> 15 pareto  x2            0.399     0.0808     4.94      0.2
#> 16 pareto  x3           -0.244     0.184     -1.32      0.2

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
#> | (Intercept)           | zero    | -1.224   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.103)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | -3.035   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.319)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 1.101    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.032)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | 1.005    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.136)  |
#> +-----------------------+---------+----------+
#> | x1                    | zero    | 0.014    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.079)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.667    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.141)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 0.484    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.020)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | -0.244   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.105)  |
#> +-----------------------+---------+----------+
#> | x2                    | zero    | 0.571    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.070)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.274    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.142)  |
#> +-----------------------+---------+----------+
#> |                       | count   | -0.324   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.033)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | 0.399    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.081)  |
#> +-----------------------+---------+----------+
#> | x3                    | zero    | -0.091   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.182)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.478    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.292)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 0.244    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.050)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | -0.244   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.184)  |
#> +-----------------------+---------+----------+
#> | Observations          |         | 1000     |
#> +-----------------------+---------+----------+
#> | Parameters            |         | 18       |
#> +-----------------------+---------+----------+
#> | alpha_nb              |         | 0.86     |
#> +-----------------------+---------+----------+
#> | C_EV                  |         | 50       |
#> +-----------------------+---------+----------+
#> | Obs. above C_EV       |         | 54       |
#> +-----------------------+---------+----------+
#> | logLik                |         | -2431.26 |
#> +-----------------------+---------+----------+
#> | AIC                   |         | 4898.5   |
#> +-----------------------+---------+----------+
#> | BIC                   |         | 4986.9   |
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
# c.lim narrows its candidates to a range around the profile maximum
# (C_EV = 98), where the ascent finds it.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log,
                  data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
                  control = evinf_control(c_search = "ascent",
                                        c.lim = c(60, 150), max.diff.par = 0.01))
tidy(hks_mod)
#> # A tibble: 16 × 6
#>    y.level term           estimate std.error statistic p.value
#>    <fct>   <chr>             <dbl>     <dbl>     <dbl>   <dbl>
#>  1 zero    (Intercept)      6.47     0.0968     66.8       0.5
#>  2 zero    troopLag        -0.0539   0.0245     -2.20      0.5
#>  3 zero    lntpop          -0.494    0.0124    -39.9       0.5
#>  4 zero    brv_AllLag_log  -0.611    0.00721   -84.8       0.5
#>  5 evi     (Intercept)     -2.41     1.63       -1.48      0.5
#>  6 evi     troopLag        -0.0505   0.0336     -1.51      0.5
#>  7 evi     lntpop           0.0683   0.153       0.447     1  
#>  8 evi     brv_AllLag_log   0.0357   0.0279      1.28      0.5
#>  9 count   (Intercept)      3.79     0.144      26.2       0.5
#> 10 count   troopLag         0.0137   0.0219      0.626     1  
#> 11 count   lntpop          -0.101    0.0113     -8.95      0.5
#> 12 count   brv_AllLag_log   0.0907   0.0155      5.85      0.5
#> 13 pareto  (Intercept)      1.30     0.360       3.61      0.5
#> 14 pareto  troopLag        -0.101    0.0528     -1.92      0.5
#> 15 pareto  lntpop          -0.136    0.0350     -3.88      0.5
#> 16 pareto  brv_AllLag_log  -0.0253   0.0247     -1.02      0.5
# }
```
