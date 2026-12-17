# Tidy function for zipboot

Tidy function for zipboot

## Usage

``` r
# S3 method for class 'zipboot'
tidy(
  x,
  component = c("all", "count", "zero"),
  coef_type = c("original", "bootstrap_mean", "bootstrap_median"),
  standard_error = TRUE,
  p_value = c("bootstrapped", "approx", "none"),
  confint = c("none", "bootstrapped", "approx"),
  conf_level = 0.95,
  approx_t_value = TRUE,
  symmetric_bootstrap_p = TRUE,
  ...
)
```

## Arguments

- x:

  A fitted bootstrapped zero-inflated Poisson model

- component:

  Which component should be shown?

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

- approx_t_value:

  Should approximate t_values be reported

- symmetric_bootstrap_p:

  Should bootstrap p-values be computed as symmetric (leaving alpha/2
  percent in each tail)? FALSE gives non-symmetric, but narrower,
  intervals. TRUE corresponds most closely to conventional p-values.

- ...:

  Other arguments to be passed to tidy

## Value

A tidy function for a bootstrapped ZIP model

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y~x1+x2+x3,data=sim_evzinb, family = "poisson", n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
zip_comp <- compare_models(model)
tidy(zip_comp$zip)
#> # A tibble: 8 × 6
#>   y.level term        estimate std.error statistic p.value
#>   <chr>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#> 1 zero    (Intercept)   -0.541    0.185     -2.92      0.2
#> 2 zero    x1            -0.227    0.101     -2.24      0.2
#> 3 zero    x2             0.491    0.0398    12.3       0.2
#> 4 zero    x3            -0.157    0.182     -0.860     0.4
#> 5 count   (Intercept)    1.81     0.304      5.96      0.2
#> 6 count   x1             0.875    0.312      2.81      0.2
#> 7 count   x2            -0.239    0.182     -1.31      0.2
#> 8 count   x3             0.660    0.333      1.98      0.2
# }
```
