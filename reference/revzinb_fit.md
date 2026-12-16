# Random draws from a fitted evzinb model

**Superseded:** kept for backwards compatibility, with no plans for
removal, but new code should use [`simulate()`](evinf-s3-predict.md),
which returns a tidy data frame (and a reproducible `"seed"` attribute)
instead of a bare vector/list.

## Usage

``` r
revzinb_fit(object, newdata = NULL, n_draws = 1)
```

## Arguments

- object:

  A fitted EVZINB object

- newdata:

  Optional newdata

- n_draws:

  Number of random draws to make

## Value

A vector of randomly drawn values from the fitted evzinb if n_draws ==
1, or a list of length n_draws with random drawn values if n_draws \> 1

## See also

[`simulate.evzinb`](evinf-s3-predict.md)

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evzinb(y~x1+x2+x3, data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 2 of 5 bootstrap replicates; consider widening c.lim.
revzinb_fit(model)
#>   [1]  43  36   0   0   0   0   1  15 223  15   0   0  15   0   5   0   0   0
#>  [19] 208   0   0   0   0   0   0  10   0   0   0 212   0  34 244   0   0   3
#>  [37]   0  14   0  38   0   0   2 174   0  59 173 191  26  16   0 288   0 182
#>  [55]   0   6   0  55   0   0   0  50   0 227   0   0   0 261  50 305   0   0
#>  [73]   0  56   0   0  12   0  12   0   0   0   0   0   1   0   0   0   0 170
#>  [91]   0 421 183   0   0  35   4   0   5   0
# }
```
