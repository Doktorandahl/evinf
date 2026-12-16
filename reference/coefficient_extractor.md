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
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 2 of 5 bootstrap replicates; consider widening c.lim.
# The four components of the model, one at a time or all together.
coefficient_extractor(model, component = "count")
#> # A tibble: 3 × 4
#>   `(Intercept)`    x1    x2    x3
#>           <dbl> <dbl> <dbl> <dbl>
#> 1          2.35 0.677 0.567 0.928
#> 2          3.04 0.446 0.872 0.582
#> 3          2.54 0.347 0.931 0.766
coefficient_extractor(model, component = "zero")
#> # A tibble: 3 × 4
#>   `(Intercept)`      x1    x2      x3
#>           <dbl>   <dbl> <dbl>   <dbl>
#> 1       -0.0498 -0.530  0.540 -0.0804
#> 2        0.193  -0.551  0.604 -0.0693
#> 3        0.992   0.0210 0.273 -0.541 
coefficient_extractor(model, component = "evi")
#> # A tibble: 3 × 4
#>   `(Intercept)`    x1     x2      x3
#>           <dbl> <dbl>  <dbl>   <dbl>
#> 1        -1.45  1.44  -0.619  0.711 
#> 2        -0.990 1.24  -0.651  0.0346
#> 3        -0.774 0.817 -0.354 -0.170 
coefficient_extractor(model, component = "pareto")
#> # A tibble: 3 × 4
#>   `(Intercept)`     x1      x2     x3
#>           <dbl>  <dbl>   <dbl>  <dbl>
#> 1         0.449 -0.600 -0.556   2.64 
#> 2         1.48  -0.148  0.0544  0.370
#> 3         1.82  -0.949  0.821  -0.197
coefficient_extractor(model, component = "all")
#> # A tibble: 12 × 5
#>    `(Intercept)`      x1      x2      x3 .component
#>            <dbl>   <dbl>   <dbl>   <dbl> <chr>     
#>  1        2.35    0.677   0.567   0.928  count     
#>  2        3.04    0.446   0.872   0.582  count     
#>  3        2.54    0.347   0.931   0.766  count     
#>  4       -0.0498 -0.530   0.540  -0.0804 zero      
#>  5        0.193  -0.551   0.604  -0.0693 zero      
#>  6        0.992   0.0210  0.273  -0.541  zero      
#>  7       -1.45    1.44   -0.619   0.711  evi       
#>  8       -0.990   1.24   -0.651   0.0346 evi       
#>  9       -0.774   0.817  -0.354  -0.170  evi       
#> 10        0.449  -0.600  -0.556   2.64   pareto    
#> 11        1.48   -0.148   0.0544  0.370  pareto    
#> 12        1.82   -0.949   0.821  -0.197  pareto    
# The competitors of compare_models(), from the same fit.
comp <- compare_models(model, hurdle_comparison = TRUE)
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: alternation limit reached
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: iteration limit reached
#> Warning: NaNs produced
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: algorithm did not converge
#> Warning: alternation limit reached
coefficient_extractor(comp$zinb)
#> # A tibble: 10 × 5
#>    `(Intercept)`     x1      x2      x3 .component
#>            <dbl>  <dbl>   <dbl>   <dbl> <chr>     
#>  1         4.04   1.04  -0.296   0.362  count     
#>  2         4.46   0.666 -0.143  -0.0751 count     
#>  3         4.32   1.44  -0.431  -1.01   count     
#>  4         3.89   1.38   0.0964 -0.702  count     
#>  5         4.09   0.694 -0.103  -0.379  count     
#>  6        -0.190 -0.984  0.629  -0.477  zero      
#>  7        -0.141 -0.842  0.648  -0.189  zero      
#>  8        -1.75   1.01  -0.565  -2.59   zero      
#>  9         0.428 -1.29   0.417  -0.915  zero      
#> 10         0.339 -0.856  0.679  -0.948  zero      
coefficient_extractor(comp$hurdle)
#> # A tibble: 10 × 5
#>    `(Intercept)`     x1      x2      x3 .component
#>            <dbl>  <dbl>   <dbl>   <dbl> <chr>     
#>  1        4.03    1.04  -0.296   0.365  count     
#>  2        4.46    0.664 -0.145  -0.0773 count     
#>  3        4.66    0.771 -0.223  -0.368  count     
#>  4        3.89    1.32   0.105  -0.644  count     
#>  5        4.09    0.667 -0.0623 -0.410  count     
#>  6        0.109  -1.00   0.599  -0.465  zero      
#>  7       -0.0624 -0.851  0.631  -0.187  zero      
#>  8        0.724  -0.306  0.315  -0.504  zero      
#>  9        0.613  -1.37   0.383  -0.722  zero      
#> 10        0.662  -0.871  0.690  -0.780  zero      
coefficient_extractor(comp$nb)
#> # A tibble: 5 × 4
#>   `(Intercept)`    x1      x2     x3
#>           <dbl> <dbl>   <dbl>  <dbl>
#> 1          3.26 1.51  -0.571  0.814 
#> 2          3.81 0.893 -0.400  0.0914
#> 3          3.51 0.651 -0.334  0.274 
#> 4          2.47 2.70   0.141  0.0897
#> 5          3.07 1.26  -0.0747 0.647 
# }
```
