# hurdleboot glance function

hurdleboot glance function

## Usage

``` r
# S3 method for class 'hurdleboot'
glance(x, ...)
```

## Arguments

- x:

  A hurdleboot object

- ...:

  Further arguments to be passed to glance()

## Value

A one-row tibble of goodness-of-fit statistics, including whether the
full-sample model converged and the number of (failed) bootstraps.
`alpha` is `NA` when the hurdle competitor's count distribution is
Poisson (round12 B1, mirroring `alpha`'s `NA` for
[`glance.zipboot()`](glance.zipboot.md)).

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
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
                family = evinf_family(zero = "hurdle"), n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# Fit only the competitor shown here.
hurdle_comp <- compare_models(model, nb_comparison = FALSE,
                              zinb_comparison = FALSE)
glance(hurdle_comp$hurdle)
#> # A tibble: 1 × 9
#>    nobs  npar  alpha   aic   bic logLik converged n_bootstraps
#>   <int> <int>  <dbl> <dbl> <dbl>  <dbl> <lgl>            <int>
#> 1  1000     9 35411. 5129. 5173. -2555. TRUE                 5
#> # ℹ 1 more variable: n_failed_bootstraps <int>
# }
```
