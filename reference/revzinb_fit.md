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
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
revzinb_fit(model)
#>    [1]   2   1   0   0  62   2   3  16   0   2  17   9   0   7   0   1   0   6
#>   [19]   3   2   2   6  95   1  11   4   0   0  93   0  14   4   4   2   0   6
#>   [37]   0   3   5   0   8   0  11   6   0   1   0   4   2   0   0   0   1   1
#>   [55]   2   0   0   2   0   0   4   0   2   6   0   0   1   5   4  51   5 162
#>   [73]   3   3   0   0  20   0   1   4   6   3  13   0   8   0   0   3   5   1
#>   [91]   2  64   5   5  17  12   1   2   1   4   0   1   0   0   0   0   0   6
#>  [109]   0   0   2   2   0   1  12   0   4   3   2   9   9  87   6   2   1   7
#>  [127]   0   4   2   1   0   1   0  21   0   0   5   5   2  11   1   4   5   0
#>  [145]   3   1   2   0   6   1   9   8   2   0   2   2   1   0   1   3   5   4
#>  [163]   0  56   1  41   5   5   0  80   1   5   7   0   0   0   5  62  13   4
#>  [181]   0   0   0   0   0   0   0   0   0   1   0   6  15   3   0   1   4   6
#>  [199]   0   0  13   0  50   3   2  20   0   9   0  12   6   0   0   2   2   0
#>  [217]  18   0   6   1   0   0   3   1  11   6   2   2   0   0   1   0   0   0
#>  [235]   6   2   4   0 318   6  11   1  76   0   0   1   1   6   0  11   0   0
#>  [253]   0   0   0   0   1   2 125   1   0   1   8   6   4  11   3   1   2   1
#>  [271]   0   5   1   0   1   0   1   0   0  11   0   0   2   0   0   3   3   0
#>  [289]   8   2   0   2  53   1   0   7  11   2   2   3 114   1   6   0   0   0
#>  [307]   4  11   0   0   7   0   4   0   3  53   1   1   0  13   5   0   2   2
#>  [325]   0   0   1   8   7   3   0   2   3   1   0   0  16   0   0   4  16   2
#>  [343]   3   1   0   0   1   0   0  21  13   3   4   4   3  79   2   0   0   5
#>  [361]   0   1   5   5   0  11   0   7  15   5   0   2   4   0   1   0   1   2
#>  [379]   0   1  24  61   0   0  61   5   2  24   0   0  35  14   0  52   0   0
#>  [397]  63   0  10   0   5   3   0   6   0   7   1   6   6   4   0   6  11  57
#>  [415]   3   3   0   2   0   5   5   0   0   0   0   4   1   0   0   0   4   0
#>  [433]   0   1   0   0   7   4   1   6   0  20   0   0  32   2   1   1   7   1
#>  [451]  51   0   1   0   0   0   0   1   4   2  51   1   4   3   3   0   1   2
#>  [469]   5   0  94   1   8   0   4  11  56   0   1   0   4   3   0   0  52   7
#>  [487]   4   1   3   5   4  43   5   0   0   2   6   0   8   0   0   6   2   0
#>  [505]   0   0   0   4  14   0   0   1   3   7   1 108   9   6   2   0   0   2
#>  [523]   1   4   7   6   3  10   3   3  50   1  12   0   0   0  59   0  66   0
#>  [541]   3  59   0   1  18   8   0   6   4   4   1   0  55   2  17   5   0   4
#>  [559]   1  52   0  20   5   5   3   5   0   1   5   1   0   5  12   1   1   5
#>  [577]   6   8   0   0   0   1   1   1   5   0   3   0   1   0   4   0 108   4
#>  [595]   0   9   1   0  23   0   0   6   1   6   3   0   0   0   6   0   0   4
#>  [613]   5   1  21   4   4   0   6   0   0   5  53   4   0   2  13   3   1   4
#>  [631]   0   0   0  11   0  10   9   1   5   3   0   0   4   0   0   1  84   0
#>  [649]   0   5   0   0  14   3   4   1   2   5   0   1   9  20   7   3   2   2
#>  [667]   0   9   0  16   0  50  13   0   9   0   1   0   0   4   2   0   0   1
#>  [685]   0   0  10   0  71   0  20   1   1   0   0   5   2 297   2   0   4   7
#>  [703]  13   0   1   1   0   1   1   0   4   0   0   1  11   3   1   0  57  16
#>  [721]   2   5   3   0   1  52   0   0   5   0   3 134   0   0   0  13   0   8
#>  [739]   2   4   0   0  71   0  51   2   0   3  17  19   0   3   0   2   0   0
#>  [757]  25  42   2   0   8  62   0   0   2   5   2   0   2   4   9   0  67   1
#>  [775]   0   0   6   1  13   0   2  28  68   0   1   0   0   0   1   0  11   6
#>  [793]  11  85   0   0   0   0   0  22   0   0   9   0   0   0   3   0  11   4
#>  [811]   2   0   3   0 310   0  15   3   3   4   0  12   7   0   0   8   0  13
#>  [829]   2   4   3  71   7   1   0   4   0   2   0   0   0   0  10   3   2   0
#>  [847]   0  13   3   0   2   1   0   0   1   4   1   0   1   0  10   5   2   1
#>  [865]   0   4   1   3   5   4   5   1   1  16  50   6   5   0   8   0   0  66
#>  [883]   0   9   1   6   0   5   1   4   0   2   5   0   6   2   7   0   9   0
#>  [901]   0   2   0   5   1   1   0   3  19   5   0   7   0  15  75  26   2   5
#>  [919]   0   0  57   4   2   0   6   0   3   0 126   3   9  10   0   0   4  14
#>  [937]   1   1   0   1   3   3  65   0   3   4  21   0   6   3   1   0   6   4
#>  [955]   0   0   1   5   0   0   3   0   1   0   5   0  22   0   1   0   1   4
#>  [973]   0   0   0   0   1   4   6  10  14   4  17   1   1   0   2  75  66   7
#>  [991]   1   0   0  37   1   9   0   1   0   0
# }
```
