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
model <- evinb(y~x1+x2+x3, data=sim_evinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
augment(model)
#> # A tibble: 1,000 × 12
#>        y     x1      x2    x3 .fitted .prob_count .prob_evi .state  .resid
#>    <dbl>  <dbl>   <dbl> <int>   <dbl>       <dbl>     <dbl> <fct>    <dbl>
#>  1     1 -0.626  1.13       0    3.06       0.973    0.0268 count  -0.186 
#>  2     0  0.184  1.11       1    8.09       0.916    0.0843 count  -1.16  
#>  3     4 -0.836 -0.871      0    3.81       0.983    0.0170 count   0.650 
#>  4    12  1.60   0.211      0   13.9        0.885    0.115  count   0.674 
#>  5     2  0.330  0.0694     1    9.97       0.919    0.0807 count  -0.400 
#>  6     4 -0.820 -1.66       0    4.64       0.985    0.0153 count   0.506 
#>  7     1  0.487  0.811      1   10.1        0.900    0.0998 count  -0.935 
#>  8     2  0.738 -1.91       1   18.5        0.919    0.0814 count  -1.18  
#>  9     5  0.576 -1.25       0    9.65       0.954    0.0457 count   0.0511
#> 10     9 -0.305  0.998      0    3.81       0.967    0.0333 count   1.70  
#> # ℹ 990 more rows
#> # ℹ 3 more variables: .post_count <dbl>, .post_evi <dbl>, .post_state <fct>
# }
```
