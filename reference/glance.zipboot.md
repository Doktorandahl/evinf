# zipboot and poissonboot glance functions

zipboot and poissonboot glance functions

## Usage

``` r
# S3 method for class 'zipboot'
glance(x, ...)

# S3 method for class 'poissonboot'
glance(x, ...)
```

## Arguments

- x:

  A poissonboot or zipboot object

- ...:

  Further arguments to be passed to glance()

## Value

A one-row tibble of goodness-of-fit statistics, including whether the
full-sample model converged and the number of (failed) bootstraps.
`alpha` is `NA`: neither baseline has a dispersion parameter (round9
E.3).

## See also

[`glance`](https://generics.r-lib.org/reference/glance.html)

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
# Fit only the competitors shown here.
zip_comp <- compare_models(model, nb_comparison = FALSE,
                           zinb_comparison = FALSE)
glance(zip_comp$zip)
#> # A tibble: 1 × 9
#>    nobs  npar alpha    aic    bic  logLik converged n_bootstraps
#>   <int> <int> <dbl>  <dbl>  <dbl>   <dbl> <lgl>            <int>
#> 1  1000     8    NA 27863. 27902. -13923. TRUE                 5
#> # ℹ 1 more variable: n_failed_bootstraps <int>
glance(zip_comp$poisson)
#> # A tibble: 1 × 9
#>    nobs  npar alpha    aic    bic  logLik converged n_bootstraps
#>   <int> <int> <dbl>  <dbl>  <dbl>   <dbl> <lgl>            <int>
#> 1  1000     4    NA 33047. 33066. -16519. TRUE                 5
#> # ℹ 1 more variable: n_failed_bootstraps <int>
# }
```
