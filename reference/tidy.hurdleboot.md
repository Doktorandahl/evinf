# Tidy function for hurdleboot

Tidy function for hurdleboot

## Usage

``` r
# S3 method for class 'hurdleboot'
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

  A fitted bootstrapped hurdle model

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

A tidy function for a bootstrapped hurdle model

## Details

[`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) fits its
own zero-hurdle coefficients on \\P(Y \> 0)\\; `component = 'zero'` here
reports them negated, so the signs are the exact negatives of what
[`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) itself
prints and the whole `$hurdle` slot reads on evinf's own \\P(\text{zero
state})\\ scale (round13 C1; verified exact, not an approximation, in
`test-compare-models-hurdle.R`). `coef(x$full_run)` gives `pscl`'s own,
unnegated, coefficients. See [`evinf_family`](evinf_family.md) and
[`compare_models`](compare_models.md).

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y~x1+x2+x3,data=sim_evzinb,
                 family = evinf_family(zero = "hurdle"), n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
hurdle_comp <- compare_models(model)
tidy(hurdle_comp$hurdle)
#> # A tibble: 8 × 6
#>   y.level term        estimate std.error statistic p.value
#>   <chr>   <chr>          <dbl>     <dbl>     <dbl>   <dbl>
#> 1 zero    (Intercept)   -0.451    0.128      -3.53     0.2
#> 2 zero    x1            -0.328    0.0313    -10.5      0.2
#> 3 zero    x2             0.504    0.0759      6.63     0.2
#> 4 zero    x3            -0.221    0.159      -1.40     0.2
#> 5 count   (Intercept)   -7.05     2.96       -2.38     0.2
#> 6 count   x1             0.807    0.142       5.70     0.2
#> 7 count   x2            -0.149    0.143      -1.04     0.2
#> 8 count   x3             0.453    0.440       1.03     0.4
# }
```
