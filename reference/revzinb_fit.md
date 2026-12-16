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
#>   [1] 179   0 182   0  90   8 187   0  41   0   0   0  88   3 170   0   0   0
#>  [19] 171   0   0  15   0   0   0  29   0   0   0   6   0   0   0   0   0 190
#>  [37]   0   0   0   0 215   0   0   0   0   0 180   0   0   0  53  37   0 220
#>  [55]   0   3   0 182   0   0   0 287   0   7 217   0   0  26 119   0   0  52
#>  [73]   0   0   0   0   0   0   0  12   0   0   0  49   0   0   5   0   0   0
#>  [91]   0 220 207 553  56   0   0   0 187   0
# }
```
