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
data(sim_evinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5,
               boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                      max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
augment(model)
#> # A tibble: 1,000 × 12
#>        y     x1      x2    x3 .fitted .prob_count .prob_evi .state  .resid
#>    <dbl>  <dbl>   <dbl> <int>   <dbl>       <dbl>     <dbl> <fct>    <dbl>
#>  1     1 -0.626  1.13       0    3.25       0.970    0.0302 count  -0.363 
#>  2     0  0.184  1.11       1    8.26       0.913    0.0872 count  -1.54  
#>  3     4 -0.836 -0.871      0    3.98       0.980    0.0196 count   0.624 
#>  4    12  1.60   0.211      0   14.0        0.884    0.116  count   0.654 
#>  5     2  0.330  0.0694     1   10.1        0.917    0.0834 count  -0.503 
#>  6     4 -0.820 -1.66       0    4.81       0.982    0.0177 count   0.282 
#>  7     1  0.487  0.811      1   10.2        0.898    0.102  count  -0.824 
#>  8     2  0.738 -1.91       1   18.7        0.917    0.0833 count  -0.977 
#>  9     5  0.576 -1.25       0    9.90       0.951    0.0490 count  -0.0236
#> 10     9 -0.305  0.998      0    4.02       0.963    0.0369 count   1.67  
#> # ℹ 990 more rows
#> # ℹ 3 more variables: .post_count <dbl>, .post_evi <dbl>, .post_state <fct>
# }
```
