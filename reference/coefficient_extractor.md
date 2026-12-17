# Bootstrap coefficient extractor

Bootstrap coefficient extractor

## Usage

``` r
coefficient_extractor(object, ...)

# S3 method for class 'evzinb'
coefficient_extractor(
  object,
  component = c("all", "count", "zero", "evi", "pareto"),
  exclude_degenerate = TRUE,
  ...
)

# S3 method for class 'evinb'
coefficient_extractor(
  object,
  component = c("all", "count", "evi", "pareto"),
  exclude_degenerate = TRUE,
  ...
)

# S3 method for class 'zinbboot'
coefficient_extractor(object, component = c("all", "count", "zero"), ...)

# S3 method for class 'hurdleboot'
coefficient_extractor(object, component = c("all", "count", "zero"), ...)

# S3 method for class 'nbboot'
coefficient_extractor(object, ...)
```

## Arguments

- object:

  a fitted model with bootstraps of class evzinb, evinb, nbboot, or
  zinbboot

- ...:

  Arguments passed to methods, in particular `component` (not for
  nbboot): one of `"count"`, `"zero"`, `"evi"`, `"pareto"` or `"all"`.
  The pre-0.9.4 names `"nb"`, `"zi"` and `"evinf"` are still accepted
  with a deprecation warning.

- component:

  Which component should be extracted

- exclude_degenerate:

  Drop bootstrap replicates flagged degenerate (default `TRUE`); see
  [`evinf_control`](evinf_control.md).

## Value

A tibble with coefficient values, one row per bootstrap and component

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# The four components of the model, one at a time or all together.
coefficient_extractor(model, component = "count")
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1     x2    x3
#>           <dbl> <dbl>  <dbl> <dbl>
#> 1         1.08  0.466 -0.315 0.189
#> 2         0.873 0.485 -0.418 0.528
#> 3         1.09  0.464 -0.280 0.202
#> 4         1.11  0.539 -0.292 0.151
#> 5         1.06  0.496 -0.276 0.258
coefficient_extractor(model, component = "zero")
#> # A tibble: 5 × 4
#>   `(Intercept)`       x1    x2      x3
#>           <dbl>    <dbl> <dbl>   <dbl>
#> 1         -1.25  0.182   0.532 -0.0369
#> 2         -1.23  0.00121 0.394 -0.288 
#> 3         -1.22  0.0971  0.791 -0.464 
#> 4         -1.27  0.101   0.579 -0.669 
#> 5         -1.69 -0.0900  0.679  0.520 
coefficient_extractor(model, component = "evi")
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1    x2     x3
#>           <dbl> <dbl> <dbl>  <dbl>
#> 1         -3.48 0.705 0.327  0.975
#> 2         -3.47 0.557 0.249  0.495
#> 3         -2.98 0.641 0.355 -0.152
#> 4         -3.18 0.732 0.162  0.546
#> 5         -3.20 0.756 0.309  0.540
coefficient_extractor(model, component = "pareto")
#> # A tibble: 5 × 4
#>   `(Intercept)`     x1    x2     x3
#>           <dbl>  <dbl> <dbl>  <dbl>
#> 1         0.737 -0.470 0.260  0.279
#> 2         1.02  -0.363 0.481  0.151
#> 3         1.13  -0.451 0.613 -0.335
#> 4         1.29  -0.210 0.389 -0.825
#> 5         0.844 -0.360 0.505  0.392
coefficient_extractor(model, component = "all")
#> # A tibble: 20 × 5
#>    `(Intercept)`       x1     x2      x3 .component
#>            <dbl>    <dbl>  <dbl>   <dbl> <chr>     
#>  1         1.08   0.466   -0.315  0.189  count     
#>  2         0.873  0.485   -0.418  0.528  count     
#>  3         1.09   0.464   -0.280  0.202  count     
#>  4         1.11   0.539   -0.292  0.151  count     
#>  5         1.06   0.496   -0.276  0.258  count     
#>  6        -1.25   0.182    0.532 -0.0369 zero      
#>  7        -1.23   0.00121  0.394 -0.288  zero      
#>  8        -1.22   0.0971   0.791 -0.464  zero      
#>  9        -1.27   0.101    0.579 -0.669  zero      
#> 10        -1.69  -0.0900   0.679  0.520  zero      
#> 11        -3.48   0.705    0.327  0.975  evi       
#> 12        -3.47   0.557    0.249  0.495  evi       
#> 13        -2.98   0.641    0.355 -0.152  evi       
#> 14        -3.18   0.732    0.162  0.546  evi       
#> 15        -3.20   0.756    0.309  0.540  evi       
#> 16         0.737 -0.470    0.260  0.279  pareto    
#> 17         1.02  -0.363    0.481  0.151  pareto    
#> 18         1.13  -0.451    0.613 -0.335  pareto    
#> 19         1.29  -0.210    0.389 -0.825  pareto    
#> 20         0.844 -0.360    0.505  0.392  pareto    
# The competitors of compare_models(), from the same fit.
comp <- compare_models(model, hurdle_comparison = TRUE)
coefficient_extractor(comp$zinb)
#> # A tibble: 10 × 5
#>    `(Intercept)`     x1     x2       x3 .component
#>            <dbl>  <dbl>  <dbl>    <dbl> <chr>     
#>  1          1.61  0.759 -0.185   0.459  count     
#>  2          1.25  0.680 -0.168   0.648  count     
#>  3          1.77  0.781 -0.277   0.150  count     
#>  4          1.64  0.752 -0.276   0.736  count     
#>  5          1.86  0.791 -0.162  -0.0233 count     
#>  6        -31.2   8.42  11.5   -11.8    zero      
#>  7        -11.9   1.70   5.47   -9.13   zero      
#>  8        -28.7   7.90  11.1   -22.3    zero      
#>  9         -9.85  1.11   4.55   -6.13   zero      
#> 10         -4.31 -0.133  2.01   -0.131  zero      
coefficient_extractor(comp$hurdle)
#> # A tibble: 10 × 5
#>    `(Intercept)`     x1      x2       x3 .component
#>            <dbl>  <dbl>   <dbl>    <dbl> <chr>     
#>  1        -6.31   0.877 -0.0863  0.537   count     
#>  2        -0.175  0.735 -0.0344  0.761   count     
#>  3        -5.59   0.864 -0.157   0.0857  count     
#>  4       -21.2    0.843 -0.192   0.799   count     
#>  5        -3.90   0.888 -0.0791  0.00180 count     
#>  6        -0.302 -0.214  0.418  -0.192   zero      
#>  7        -0.182 -0.343  0.427  -0.487   zero      
#>  8        -0.350 -0.328  0.610  -0.382   zero      
#>  9        -0.406 -0.370  0.467  -0.499   zero      
#> 10        -0.649 -0.428  0.507   0.136   zero      
coefficient_extractor(comp$nb)
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1     x2      x3
#>           <dbl> <dbl>  <dbl>   <dbl>
#> 1          1.59 0.739 -0.204  0.490 
#> 2          1.23 0.667 -0.204  0.665 
#> 3          1.74 0.756 -0.301  0.163 
#> 4          1.62 0.739 -0.296  0.750 
#> 5          1.79 0.792 -0.235 -0.0200
# }
```
