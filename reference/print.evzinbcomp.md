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
data(genevzinb2)
model <- evzinb(y~x1+x2+x3,data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [173, 263]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
print(compare_models(model))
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
#> 
#> Model comparison of evzinb
#>  Compared models: nb, zinb
#>  Number of compared models: 2
#>  Number of bootstraps:5
#> 
#> Fit summary
#>  model nobs npar logLik   aic   bic
#>  model  100   18 -254.0 544.1 591.0
#>     nb  100    4 -273.2 556.4 569.4
#>   zinb  100    9 -266.1 550.3 573.7
#> 
#> Paired bootstrap fit comparison (evinf - compared)
#>   negative median favours the extreme-value model
#> 
#>  model metric median_difference prop_evinf_better n_pairs
#>     nb    aic          -27.4400             1.000       3
#>     nb    bic            6.4320             0.333       3
#>     nb   rmse         1014.0000             0.000       3
#>     nb  rmsle            0.6163             0.000       3
#>   zinb    aic          -12.4600             1.000       3
#>   zinb    bic           10.9900             0.333       3
#>   zinb   rmse         1001.0000             0.000       3
#>   zinb  rmsle            0.6902             0.000       3
# }
```
