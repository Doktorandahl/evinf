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
data(sim_evinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evinb(y ~ x1 + x2 + x3, data = sim_evinb, n_bootstraps = 5,
               boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                      max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
revinb_fit(model)
#>    [1]   1   6   3  11   2   1   4   5   3   2   0  12   5   1   2   1   3   3
#>   [19]   6   1  51   1   0   2   6  58   5  68   4   6  17   2   1   6   0   1
#>   [37]   5   1   2   3   0   9  12   6   6   4  96  15   5   2   2   0   0   0
#>   [55]   1  10   0   0   4   0  22   0   1   2   0  10   1   3   1   6   2   2
#>   [73]   3   0   3   4   2   7   7   0   1   5  17   0  10   2  63   2   1  71
#>   [91]   0   4  32   4  13   6   0   1 134   0   1   9   2   3   2   6  12   0
#>  [109]   2  16   1   1   3   3   3   2   0  10   0   5   3   9   2   1   1   0
#>  [127]   1   3   0   0   0   0   3   3   8   2   7   1   6  10   0   6   1   1
#>  [145]   0   3   4   7   2   0  10   0   0   0   2   0  14   3   0   6   3   9
#>  [163]   5   6   7  73   1   9   9   2   9   0   1   6   1   0   8  11  14   3
#>  [181]   0   7   0   2   1   1  36   2   2   0   1   5   6   7   0   3   9   8
#>  [199]  15   2   0   2   2   7   0   4  58  59   2   0  66   3   3   0   6  63
#>  [217]  86   1   6   5  50   1   5   4   1   4   4   3  54  13   1   5   3  16
#>  [235]  19   1   0   7  83  12   3   4   1   1   7   0  68   3   5 105   3   0
#>  [253]   1   0   5  19   1   5   8   4   7  22   1   7  14   0   1   1  13   1
#>  [271]   1 136   0  13   0   0   0  14   1  19   5   3   2   1   0   6   2   2
#>  [289]   4   6   1   1   4   1   1   3   0   6   0   1   2   3  31  16   1  51
#>  [307]   1   0   6   2  19   2   2   1   2   6   6   4   7   1   2   3   2   2
#>  [325]   2   5   0   2   4   3   2   0   1  73   1   0   9   2   6 101  10   2
#>  [343]   3   1   0   0  20   9   7  12  26  10   1   4  90   3   9   2   3   4
#>  [361]   1  10  16   6   0   2   4   0   2   3   1  16   1   2   6   3   2   3
#>  [379]   0  19  51   9   1   5   5   2   0 111   2   3   6   7  12   0   2   0
#>  [397] 714 134   2   3   5   5   6   2   8  11   5   3  17   3  69   9   9   1
#>  [415]   2  17   3   0   1  13  63   0   1   0  93   5   0   0   0   1   1   0
#>  [433]   1   3   7   0   3   2   0   4   3   5  92   1   4   2   2  10   3   0
#>  [451]   9   1   3   0   0   2   3   2  18   2   0  12   5   4  73   3   3   0
#>  [469]   7  10  10   5   4   6   8   2   5   1  14   5   6   8   5   2   3  14
#>  [487]   0   1   2   3   1  36   6   3  24   5   6   3  14   0   3   0   0   1
#>  [505]   6  77   2   7   4   2   0   1   3  13   6   1   1  16   2   0  15   7
#>  [523]   0   7   5   0   1   3   1   2   1   3   4   0  71   0   7   8   2   1
#>  [541]   0   8   0   3  14  60   1  11   0   0   2   1   1   3  63   0   0  53
#>  [559]   6   1   0   6   5   0   9 213  61   2   1  14   3   2  78   1  11  13
#>  [577]   4  13   0   1   0   1  31   3   1   2   2   6   3   4   2   0   4   3
#>  [595]   1   6   1   4  19   1   2   4  71   0   2   6   3   0  54   0   2   5
#>  [613]   1   2  14   1   6   0   4   1  78   3   7  20   3  11  55   0   6   9
#>  [631]   0   1   3   0   2   3  12  11   6  24   0   0   3   1  61   2  10   0
#>  [649]   0   0   0   3  28   1  12   0   8   6   8   1   6   1   3   1   1  53
#>  [667]   5   3   2   0   1   1   1   6   1   1   5   0   1   1   4   0  16   0
#>  [685]   1   4   1  15   6   0  85   1   2   0  19   4   0   6   1  11   2   2
#>  [703]  12   3   0   0   0   2  75  61   2   1   1   0   2   2   5   0   9  53
#>  [721]   0   3   3   0   2   8   1   3   0   0   0   4   4   0   3   0   1   0
#>  [739]   3   5   0   1  17   1   3   4   4   0  55  16   0   1   3  90   6  61
#>  [757]   4   2  26   2   7   6   4   4   2  19   2   2   1   1   2   0   1  10
#>  [775]   0   0  58   0   5  23   4  15   0   8  11   2  14   2   5  10   4   3
#>  [793]  11  50   7   2   1   0   2  11   0   1   0   1   2   2   4   0   0   1
#>  [811]   1   0   1   0   0  10   2   3   0   1   0   4   3   9   3   7   0  10
#>  [829]   4  11   6   7   2   0   2  62   1   3   0   3   0   0   7   1   0   4
#>  [847]   2   3   0   0  58   4   1   1   1   1   1   0  12   3   4   3   0   6
#>  [865]   1  16   0   4   3  14   1   3   2   1   2   0   3  15   1   3   3   9
#>  [883]   0  23 806  14   4   2   3   3  50   4   7   2   2  56   1   3   0   0
#>  [901]   0   2   3   2   4   1   3   1  12   0   4   2   0   2  53   3   7 178
#>  [919]  12  70   7  35  12   1   2   3   2   3  21  11   0   9 101   1   1  42
#>  [937]  54   1   4   3   4  57   3   0   2   9   5   6   1  14   2   3   7   0
#>  [955]   2   5   7   1   1   0  10   0   0   4   1   0   0   2   2   0   4   4
#>  [973]   0   7   0   2   0   4  12   3   7  12   2   3   4   6  10   2   1   7
#>  [991]   3   2   0   5   9   3   3   0   0   1
# }
```
