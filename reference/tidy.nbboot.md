# Tidy function for nbboot

Tidy function for nbboot

## Usage

``` r
# S3 method for class 'nbboot'
tidy(
  x,
  coef_type = c("original", "bootstrap_mean", "bootstrap_median"),
  standard_error = TRUE,
  p_value = c("bootstrapped", "approx", "none"),
  confint = c("none", "bootstrapped", "approx"),
  conf_level = 0.95,
  ci_type = c("percentile", "basic", "normal", "bc"),
  approx_t_value = TRUE,
  symmetric_bootstrap_p = TRUE,
  include_ylev = FALSE,
  ...
)
```

## Arguments

- x:

  A fitted bootstrapped zero-inflated model

- coef_type:

  What type of coefficient should be reported, original, bootstrapped
  mean, or bootstrapped median

- standard_error:

  Should bootstrapped standard errors be reported?

- p_value:

  What type of p-value should be reported? Bootstrapped p_values,
  approximate p-values, or none?

- confint:

  What type of confidence intervals should be reported? Bootstrapped
  p_values, approximate p-values, or none?

- conf_level:

  Confidence level for confidence intervals

- ci_type:

  The bootstrap interval for `confint = "bootstrapped"`: `"percentile"`
  (the default), `"basic"`, `"normal"` or `"bc"`; see
  [`confint.evzinb`](confint.evzinb.md).

- approx_t_value:

  Should approximate t_values be reported

- symmetric_bootstrap_p:

  Should bootstrap p-values be computed as symmetric (leaving alpha/2
  percent in each tail)? FALSE gives non-symmetric, but narrower,
  intervals. TRUE corresponds most closely to conventional p-values.

- include_ylev:

  Logical. Should y.lev be included in the tidy output? Makes for nicer
  tables when using modelsummary

- ...:

  Other arguments to be passed to tidy

## Value

A tidy function for a bootstrapped nb model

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
# Fit only the competitor shown here. init_theta starts glm.nb() near its
# estimate (about 0.29) rather than from a Poisson fit, which need not
# converge on every resample.
nb_comp <- compare_models(model, zinb_comparison = FALSE,
                          init_theta = 0.3)
tidy(nb_comp$nb)
#> # A tibble: 4 × 5
#>   term        estimate std.error statistic p.value
#>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#> 1 (Intercept)    1.68      0.162     10.4      0.2
#> 2 x1             0.706     0.133      5.33     0.2
#> 3 x2            -0.269     0.122     -2.21     0.2
#> 4 x3             0.407     0.193      2.10     0.2
# }
```
