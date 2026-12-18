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
  nbboot): one of `"count"`, `"zero"`, `"evi"`, `"pareto"` or `"all"`,
  and `"scale"` for an `evinf_family(ev = "gpd")` fit. The pre-0.9.4
  names `"nb"`, `"zi"` and `"evinf"` are still accepted with a
  deprecation warning.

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
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# The four components of the model, one at a time or all together.
coefficient_extractor(model, component = "count")
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1     x2    x3
#>           <dbl> <dbl>  <dbl> <dbl>
#> 1          1.07 0.490 -0.359 0.186
#> 2          1.12 0.498 -0.299 0.194
#> 3          1.13 0.501 -0.270 0.166
#> 4          1.13 0.464 -0.299 0.205
#> 5          1.06 0.519 -0.323 0.294
coefficient_extractor(model, component = "zero")
#> # A tibble: 5 × 4
#>   `(Intercept)`     x1    x2     x3
#>           <dbl>  <dbl> <dbl>  <dbl>
#> 1         -1.19 0.0815 0.500 -0.262
#> 2         -1.20 0.108  0.491 -0.689
#> 3         -1.07 0.203  0.541 -0.539
#> 4         -1.36 0.273  0.666 -0.272
#> 5         -1.16 0.123  0.528 -0.460
coefficient_extractor(model, component = "evi")
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1      x2    x3
#>           <dbl> <dbl>   <dbl> <dbl>
#> 1         -2.99 0.569  0.0627 0.558
#> 2         -3.68 0.635 -0.0298 1.04 
#> 3         -3.32 0.910  0.250  0.726
#> 4         -2.99 0.633  0.181  0.731
#> 5         -2.93 0.570  0.323  0.238
coefficient_extractor(model, component = "pareto")
#> # A tibble: 5 × 4
#>   `(Intercept)`     x1    x2      x3
#>           <dbl>  <dbl> <dbl>   <dbl>
#> 1         1.01  -0.237 0.449 -0.134 
#> 2         1.22  -0.409 0.469 -0.453 
#> 3         0.874 -0.377 0.409 -0.0274
#> 4         1.13  -0.273 0.357 -0.304 
#> 5         0.960 -0.151 0.268 -0.425 
coefficient_extractor(model, component = "all")
#> # A tibble: 20 × 5
#>    `(Intercept)`      x1      x2      x3 .component
#>            <dbl>   <dbl>   <dbl>   <dbl> <chr>     
#>  1         1.07   0.490  -0.359   0.186  count     
#>  2         1.12   0.498  -0.299   0.194  count     
#>  3         1.13   0.501  -0.270   0.166  count     
#>  4         1.13   0.464  -0.299   0.205  count     
#>  5         1.06   0.519  -0.323   0.294  count     
#>  6        -1.19   0.0815  0.500  -0.262  zero      
#>  7        -1.20   0.108   0.491  -0.689  zero      
#>  8        -1.07   0.203   0.541  -0.539  zero      
#>  9        -1.36   0.273   0.666  -0.272  zero      
#> 10        -1.16   0.123   0.528  -0.460  zero      
#> 11        -2.99   0.569   0.0627  0.558  evi       
#> 12        -3.68   0.635  -0.0298  1.04   evi       
#> 13        -3.32   0.910   0.250   0.726  evi       
#> 14        -2.99   0.633   0.181   0.731  evi       
#> 15        -2.93   0.570   0.323   0.238  evi       
#> 16         1.01  -0.237   0.449  -0.134  pareto    
#> 17         1.22  -0.409   0.469  -0.453  pareto    
#> 18         0.874 -0.377   0.409  -0.0274 pareto    
#> 19         1.13  -0.273   0.357  -0.304  pareto    
#> 20         0.960 -0.151   0.268  -0.425  pareto    
# The competitors of compare_models(), from the same fit.
# init_theta starts glm.nb() near its estimate (about 0.29) rather than
# from a Poisson fit, which need not converge on every resample.
comp <- compare_models(model, hurdle_comparison = TRUE, init_theta = 0.3)
coefficient_extractor(comp$zinb)
#> # A tibble: 10 × 5
#>    `(Intercept)`     x1     x2      x3 .component
#>            <dbl>  <dbl>  <dbl>   <dbl> <chr>     
#>  1          1.75  0.728 -0.429   0.360 count     
#>  2          1.39  0.717 -0.374   0.873 count     
#>  3          1.63  0.974 -0.147   0.544 count     
#>  4          1.79  0.647 -0.306   0.507 count     
#>  5          1.78  0.640 -0.128   0.461 count     
#>  6       -134.   42.9   39.0   -48.7   zero      
#>  7       -212.   67.1   62.2   -72.8   zero      
#>  8         -5.09  1.30   2.31   -4.02  zero      
#>  9        -51.4  13.6   19.3   -38.6   zero      
#> 10         -4.28  0.546  1.96   -2.10  zero      
coefficient_extractor(comp$hurdle)
#> # A tibble: 10 × 5
#>    `(Intercept)`     x1      x2     x3 .component
#>            <dbl>  <dbl>   <dbl>  <dbl> <chr>     
#>  1        -7.86   0.833 -0.363   0.408 count     
#>  2        -7.82   0.814 -0.315   0.983 count     
#>  3        -1.35   1.13  -0.0834  0.570 count     
#>  4        -7.51   0.754 -0.249   0.560 count     
#>  5        -6.64   0.731 -0.0518  0.518 count     
#>  6        -0.434 -0.292  0.501  -0.284 zero      
#>  7        -0.315 -0.280  0.456  -0.546 zero      
#>  8        -0.382 -0.279  0.410  -0.473 zero      
#>  9        -0.518 -0.158  0.553  -0.282 zero      
#> 10        -0.361 -0.287  0.440  -0.444 zero      
coefficient_extractor(comp$nb)
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1     x2    x3
#>           <dbl> <dbl>  <dbl> <dbl>
#> 1          1.73 0.696 -0.444 0.375
#> 2          1.36 0.683 -0.397 0.898
#> 3          1.56 0.936 -0.193 0.608
#> 4          1.74 0.611 -0.329 0.562
#> 5          1.72 0.619 -0.170 0.506
# }
```
