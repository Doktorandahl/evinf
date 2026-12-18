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
#>    [1]    0    1    5    6   11    1    1    2    9    8    4    2    1    0
#>   [15]   10    5    1    1    0    0   13    4    1    1    2   52    1    2
#>   [29]    0    5   13   17   11    3    1    1    1    8   26    6    0    3
#>   [43]    2    1    3    1  123    1    0   77    0    1    4    2    3    2
#>   [57]    1    5    2    0   21    5    2    8    6    4    2    4    4   21
#>   [71]   57    3  166    2    1    6    2   12    1    3    1    3    8    2
#>   [85]    0    3    8    0    7    7    0    1   11    8  108   51   54    1
#>   [99]    2    3    0   10    3    0   11   78    1    4    2    1    3    0
#>  [113]    5    0   15    1  295    0    1    4    2   12    0    0    1   29
#>  [127]    3    8    5    0    6    6    2    0    1    1    7    7    4    6
#>  [141]    0    2    1    1    3    5    2    1    2    0   27    2    4    2
#>  [155]    0    0    6    0    0    2    7    4    1  207    3   51    1    3
#>  [169]    3    6   20    3    7    1    0    1    6   16    1    9    0    2
#>  [183]    6    0    2    0    3    2    0    5    1   51    1    9    5    1
#>  [197]    4   13   11    3    6    5   23    6    1   10    6    9    5    4
#>  [211]    1    4    2    2    5    1    0    0    4    0    2    0    1    0
#>  [225]    5   61    3    0    1   61    5    2    0    1    2    6    1    1
#>  [239]    2    6    1   68   11   12    9    1    0    0    1    4    1    5
#>  [253]    0    1    5    1    0    0   13    3    3    0    9   13   21    6
#>  [267]   70    0    2   50    1   10    1  239   54    2    1    1    1    1
#>  [281]    5    1    0    0    0    4    3    0    4   13    0    1    2    0
#>  [295]    2    7    5    6    5    1    3    1    4   12    8   61   19    1
#>  [309]    3    3    5    0    3    0    0    1    0    2    0    1   12    4
#>  [323]    1    1    5    5    1    2    0    2    1    6    0    3    1    3
#>  [337]    1    2    6    9   12    7    2    7    0    1   19    3  140   11
#>  [351]  144    2    0    1    1    1   92    6    2    3    1    7   10   10
#>  [365]    2    2    0   10    1    0    0   12    1    2    0   72    0    2
#>  [379]    2   10    4    3    2    0   51    2    0    0    0    0    8    0
#>  [393]   12    7    3    0   43    5    4    3    2    3    4    0    1    0
#>  [407]    2    1   26    3   66    2    4    8    2    5    4    1    0   12
#>  [421]   15    0    1    0    4    5    3    0    6    0    3    5    0    0
#>  [435]    1    3    0    4    0    4   21   14    7   66    3    0    0   13
#>  [449]    9    0  158    3    6    3    2    0    2    2    1    3    4   78
#>  [463]    5    1    6    0    3    5    1    6    0    7    5    0    3    2
#>  [477]    4   15    4    0    0    2    5    1   39   10    5    0    7   53
#>  [491]   12   75    4    1  299    1    0    7    5    5   56    6    0    1
#>  [505]    3  143    1   62    7    0    4    2    2    0    1    1    1    5
#>  [519]    3    3    1    1    0    1    5    8    0    0    5    1    7    6
#>  [533]    6    1   18    0    1    2    2    3    2    2   15    8   17   12
#>  [547]    5    4    0    5    5    2    0    3   56    1    0    0    5    0
#>  [561]    1    2   13    4    1   26    2    0    3    6    0    2    4    2
#>  [575]    2    7   82    2    0    0    2    8    5    2    2    1    5    2
#>  [589]    3    0    1    3  137    1    0    2    5    0    2    2    2   12
#>  [603]   15    2    8    1    4    6    6   10    5    9    7    8  125    0
#>  [617]    1    5    1    3    4    1   12    9  129    4    2    0    5    2
#>  [631]    0   17    1    5   10    2    2    6    0   14    0    2    1    1
#>  [645]    3    1   66    1    2    3    2    3   83    0    3    0    2    3
#>  [659]    3    3    5  232    5    1    7   11   20    3    2   68    0   86
#>  [673]    0    1   12    1    1    1    6    1    1    3    2    2    0    3
#>  [687]    4   14    0    4   17    8    3    0    1    5    2    2    2    1
#>  [701]    0   16   16    0    0    4    0    3   12    3  110    2    0    1
#>  [715]    1    2   27   87    1   10    6    1   50    4    2    1    0    5
#>  [729]   11    4    1    6    5    1    9    1    4    6   15    4    0    1
#>  [743]  148    6    0    0    3    1    2    1    2    3    4    5    8    0
#>  [757]  266   18    3    0    1    1    0   69    2    8    6    1    2    1
#>  [771]   10    6   10    0   18    8    3    0    5    9    1    6    2    0
#>  [785]   11    0   54    0    3    0  154    6    3   54    1    2    0    1
#>  [799]    1    3    0    3    1    0    2    1    7    5   97    1    9    9
#>  [813]   12    0    0    7    5    0    5    4    3    3    2    5    5    3
#>  [827]    0    7    3    7    0 3016  175    0    1  109   59   14    1    1
#>  [841]    2    0   70    3    1    0    3    7    1    2   78    2    3    0
#>  [855]    2    2    1    3    0    1   16    3    0    5   18   69    1    2
#>  [869]   13    7    4    5    3    8    5    3   11   52   16    4    0    6
#>  [883]    2  100    2   17    3    2   52    2    3   11   14    9   16    0
#>  [897]    0    3    1    2    2   10    0    0    0    1    9    9    2    1
#>  [911]    0    5   52   15    0    1    4    4    4   10    7    9    5    2
#>  [925]    5    2    1    1    2    1    1    3    4    0    2    6    1    0
#>  [939]   10    1    0    2    4    1    0   13   13   10   51    3   79    2
#>  [953]    3    3    0    0    2    1   66    1    0    5    0   53    0    0
#>  [967]    7    7   29    0   62    9    0    1    2    2    0  155  554    7
#>  [981]    4   10    2    3    1    1    1    1    6    1    1    0    3    0
#>  [995]    1    4    1    2    5    3
# }
```
