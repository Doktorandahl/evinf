# Tidy function for poissonboot

Tidy function for poissonboot

## Usage

``` r
# S3 method for class 'poissonboot'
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

  A fitted bootstrapped Poisson model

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

A tidy function for a bootstrapped Poisson model

## Examples

``` r
# \donttest{
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, family = "poisson",
                n_bootstraps = 5, boot_seed = 1,
                control = evinf_control(c_search = "ascent",
                                        max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# Fit only the competitor shown here.
pois_comp <- compare_models(model, nb_comparison = FALSE,
                            zinb_comparison = FALSE,
                            zip_comparison = FALSE)
tidy(pois_comp$poisson)
#> # A tibble: 4 × 5
#>   term        estimate std.error statistic p.value
#>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#> 1 (Intercept)    1.30      0.600      2.17     0.2
#> 2 x1             0.925     0.342      2.71     0.2
#> 3 x2            -0.386     0.174     -2.23     0.2
#> 4 x3             0.778     0.385      2.02     0.2
# }
```
