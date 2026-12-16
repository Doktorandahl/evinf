# Random draws from a fitted evinb model

**Superseded:** kept for backwards compatibility, with no plans for
removal, but new code should use [`simulate()`](evinf-s3-predict.md),
which returns a tidy data frame (and a reproducible `"seed"` attribute)
instead of a bare vector/list.

## Usage

``` r
revinb_fit(object, newdata = NULL, n_draws = 1)
```

## Arguments

- object:

  A fitted EVINB object

- newdata:

  Optional newdata

- n_draws:

  Number of random draws to make

## Value

A vector of randomly drawn values from the fitted evinb if n_draws == 1,
or a list of length n_draws with random drawn values if n_draws \> 1

## See also

[`simulate.evinb`](evinf-s3-predict.md)

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evinb(y~x1+x2+x3, data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 1 of 5 bootstrap replicates; consider widening c.lim.
revinb_fit(model)
#>   [1]  152  241    0    0  136    1  202    0  177    0    1    0  644    0    0
#>  [16]    0    0   15    0    0    0    0    0  118    0    2    0    0    0    3
#>  [31]    1   12  212   90    0  176    0    0    0    7    0    0    0  185    0
#>  [46] 1404  337    3  218    0    0    0    0    4    0   13    0  187  777    4
#>  [61]    0    0    0   13  194    1    0    2   73    0    3    0   72    1    0
#>  [76]    1  179   15    0    0    0    0    2    4    0    0    0  150    5    0
#>  [91]    0   13    0  419    0    1  369    0    0    0
# }
```
