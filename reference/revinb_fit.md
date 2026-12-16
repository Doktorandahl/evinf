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
#>   [1]    0   57    0    0    0    0  221  215    8  200    0    0  199    0    0
#>  [16]    0  193    4    0   17    4    0    0    1    0    0   13    0    0    0
#>  [31]    0    0    6    2    4    0    5    0    0    0  187    0    0    1    0
#>  [46]    0   10    0  498    0    1  185    0    0  235    0    0    0  448    1
#>  [61]    0 1050    0    0    0    9    0    1    0    4    3    0  171 1273    0
#>  [76]    0    0    0    0   81    0    0    0    0    1    9    0    0    0    8
#>  [91]    0    0    2    4   92    0    2    0    4    0
# }
```
