# Augment data with fitted values, residuals and state classification

Augment data with fitted values, residuals and state classification

## Usage

``` r
# S3 method for class 'evinb'
augment(x, data = NULL, newdata = NULL, seed = NULL, ...)
```

## Arguments

- x:

  A fitted `evinb` model.

- data, newdata:

  Data to augment. `newdata` takes precedence over `data` when both are
  given (the broom convention); both default to `NULL`, in which case
  the model's own estimation data is used.

- seed:

  Optional seed for the randomized quantile residual (`.resid`); see
  `residuals(type = "quantile")`.

- ...:

  Unused.

## Value

See [`augment.evzinb`](augment.evzinb.md); `evinb` has no zero state, so
`.prob_zero`/`.post_zero` are not produced.

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evinb(y~x1+x2+x3, data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 1 of 5 bootstrap replicates; consider widening c.lim.
augment(model)
#> # A tibble: 100 × 12
#>        y      x1     x2      x3 .fitted .prob_count .prob_evi .state  .resid
#>    <dbl>   <dbl>  <dbl>   <dbl>   <dbl>       <dbl>     <dbl> <fct>    <dbl>
#>  1     2  0.702  -0.134 -0.253    42.4        0.845    0.155  count   0.232 
#>  2     0  0.654   2.29   1.03     73.7        0.956    0.0437 count  -0.387 
#>  3     0  1.94    2.81   1.56    517.         0.844    0.156  count  -2.28  
#>  4     0 -0.772  -1.15  -1.25      8.92       0.957    0.0425 count  -0.936 
#>  5   184  0.332   1.23   1.13     51.7        0.938    0.0619 count   1.24  
#>  6    23  0.0440 -0.625  0.861    44.1        0.865    0.135  count   0.656 
#>  7     0  1.62    0.813 -0.453    75.0        0.781    0.219  count  -0.816 
#>  8   207  1.25    0.304  0.372    89.2        0.757    0.243  count   1.05  
#>  9     2  0.366  -0.324  0.0459   36.8        0.870    0.130  count   0.304 
#> 10     0  0.787   1.03  -0.425    30.4        0.921    0.0788 count   0.0769
#> # ℹ 90 more rows
#> # ℹ 3 more variables: .post_count <dbl>, .post_evi <dbl>, .post_state <fct>
# }
```
