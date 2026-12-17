# zinbboot and nbboot glance functions

zinbboot and nbboot glance functions

## Usage

``` r
# S3 method for class 'zinbboot'
glance(x, ...)

# S3 method for class 'nbboot'
glance(x, ...)
```

## Arguments

- x:

  An nbboot or zinbboot object

- ...:

  Further arguments to be passed to glance()

## Value

A one-row tibble of goodness-of-fit statistics, including whether the
full-sample model converged and the number of (failed) bootstraps.

## See also

[`glance`](https://generics.r-lib.org/reference/glance.html)

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y~x1+x2+x3,data=sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
zinb_comp <- compare_models(model)
#> Warning: glm.fit: algorithm did not converge
#> Warning: alternation limit reached
glance(zinb_comp$zinb)
#> # A tibble: 1 × 9
#>    nobs  npar alpha   aic   bic logLik converged n_bootstraps
#>   <int> <dbl> <dbl> <dbl> <dbl>  <dbl> <lgl>            <int>
#> 1  1000     9  3.40 5216. 5260. -2599. TRUE                 5
#> # ℹ 1 more variable: n_failed_bootstraps <int>
# }
# \donttest{
data(sim_evzinb)
model <- evzinb(y~x1+x2+x3,data=sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
zinb_comp <- compare_models(model)
#> Warning: glm.fit: algorithm did not converge
glance(zinb_comp$nb)
#> # A tibble: 1 × 9
#>    nobs  npar alpha   aic   bic logLik converged n_bootstraps
#>   <int> <int> <dbl> <dbl> <dbl>  <dbl> <lgl>            <int>
#> 1  1000     4  3.46 5225. 5250. -2608. TRUE                 5
#> # ℹ 1 more variable: n_failed_bootstraps <int>
# }
```
