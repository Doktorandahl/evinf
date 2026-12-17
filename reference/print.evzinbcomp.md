# Print method for compare_models() output

Shows the compared models, a compact
[`glance()`](https://generics.r-lib.org/reference/glance.html) table
(one row per slot, key fit statistics only), and the paired bootstrap
comparison from [`compare_fit()`](compare_fit.md) (round10 I.4, audit
§5.9) – previously only the compared-model names and bootstrap count.

## Usage

``` r
# S3 method for class 'evzinbcomp'
print(x, metrics = c("aic", "bic", "rmse", "rmsle"), ...)
```

## Arguments

- x:

  An `evzinbcomp` object returned by
  [`compare_models`](compare_models.md).

- metrics:

  Metrics for the [`compare_fit()`](compare_fit.md) table; see there.

- ...:

  Not used

## Value

`x`, invisibly.

## Hurdle sign convention (round13 C1)

[`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) fits its
own zero-hurdle component on \\P(Y \> 0)\\; when a `hurdle` slot is
present, its zero-component coefficients (see
`tidy(x$hurdle, component = "zero")`) are reported negated onto evinf's
own zero-state scale (\\P(\text{zero state})\\), so the signs are the
exact negatives of what
[`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) itself
prints and a side-by-side coefficient table reads directly, row for row.
`coef(x$hurdle$full_run)` gives `pscl`'s own, unnegated, coefficients.
See [`evinf_family`](evinf_family.md).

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
# init_theta starts glm.nb() near its estimate (about 0.29) rather than
# from a Poisson fit, which need not converge on every resample.
print(compare_models(model, init_theta = 0.3))
#> 
#> Model comparison of evzinb
#>  Compared models: nb, zinb
#>  Number of compared models: 2
#>  Number of bootstraps:5
#> 
#> Fit summary
#>  model nobs npar  logLik    aic    bic
#>  model 1000   18 -2431.3 4898.5 4986.9
#>     nb 1000    4 -2607.6 5225.3 5249.8
#>   zinb 1000    9 -2598.8 5215.6 5259.8
#> 
#> Paired bootstrap fit comparison (evinf - compared)
#>   negative median favours the extreme-value model
#> 
#>  model metric median_difference prop_evinf_better n_pairs
#>     nb    aic         -353.3000                 1       5
#>     nb    bic         -289.5000                 1       5
#>     nb   rmse           -0.2859                 1       5
#>     nb  rmsle           -0.1196                 1       5
#>   zinb    aic         -329.9000                 1       5
#>   zinb    bic         -285.8000                 1       5
#>   zinb   rmse           -0.2103                 1       5
#>   zinb  rmsle           -0.1208                 1       5
# }
```
