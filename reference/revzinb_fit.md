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
#>    [1]    0    1    4   50    0    0    4   21    3    0    8   83   10    4
#>   [15]    9    0    3    0    6    3    4    0   61    1    0    5    0    0
#>   [29]    1    0   10    0    0    0    5    1    0    0    2   52    3    0
#>   [43]   11    9    0    1    0    5   52    2    0    2    0    0    7   32
#>   [57]    0    3    2    0   60   56    5   13    2    5    1   35    5  106
#>   [71]    1    1   11    1    0    1    6    1    6    8    3    0    5    1
#>   [85]   51    5    1    1    0    8    3    1    4    0    0    1    0    0
#>   [99]    1    2    0    0    1    3    0  161    0    5    0    0    0    0
#>  [113]    0    3    1    3   14    0    9   10    7    5    9    0    0    5
#>  [127]    8   11    3    2    0    0    4    0    0    4    7    3    0    1
#>  [141]    5    0    0    0    1   67   39    7    0    7   19    4   54    5
#>  [155]    0    0    1    1    0    0    8    6    0    2    2    0    3    0
#>  [169]    0    8  106    0    4    4    0    1   28   11    0   13    0   11
#>  [183]    4    5    1    3    7    0    0    0    3   13    7    3    5    0
#>  [197]    7    0   54    2    8    0   23  215   10   60   18    6    0    2
#>  [211]    1   69   21    1    3   25    0    1    1    2    0    1    3   68
#>  [225]    0    9    7    3    0    3    2    0   16    0    0    0    1    0
#>  [239]    2    1    0    0    9    4   70    0    1    1    0    8   52    0
#>  [253]    0    0    9   21    0    0    4    3   12    1    4   17    0    6
#>  [267]    1    0   11    0    0    1    1    0    2    2    0    3    2    0
#>  [281]    0    0    2    0    0    4    0    0    2    2    5    0    5    1
#>  [295]    4   11    6    1    3    2    2    0   46    0    2   13    5    0
#>  [309]    1    0    0    0    0    2    1    0    1    0    2    4    1    0
#>  [323]    3    1    0    4    0   51    1   36    0    1    1    2    2   53
#>  [337]    0    0   21    4    9    0   33    0    0    3    5    3    5   13
#>  [351]    8    7    0    1   18   47    0    3    0    0    0   50    4    3
#>  [365]    2    6    4   22    0    2   69    0    2    0    3    4    1    0
#>  [379]    3   14    4    3    0    2    3   27    0    0    0    3   13    0
#>  [393]    5    2    9    0   23    7    1    0    0   15    0    3    0    0
#>  [407]    0   13   54    0    1    6    3    0    0   22    2    0    1    7
#>  [421]    0    4    0    0    3    8    0    0    0    1    3    0    0    1
#>  [435]    0   50    1    2    0    3   13    0    0    2    3    3    0    1
#>  [449]    8    0    3   50    4    3    3   10    0   61    0    4    0    0
#>  [463]    0   19    0    2    5    2    4   15    4    6   41    5    0    4
#>  [477]    0    4    0    0   11    0    4    2    0    0    1    0    1    3
#>  [491]    0    0    0    6   13    0    0    0    3    0    1    1    0    9
#>  [505]    3    5    5    0    3    1    1    3    4    3    0    0    2    0
#>  [519]    0    0   11    0    0    5    1    4    3    6   15    6    0    0
#>  [533]    6    7    6    0    8    0    2    1    0    2    2    3    1    0
#>  [547]    0    0    2    0    0    3    0    4    0    3    4    0    3    0
#>  [561]    8    3    0    1    4    0    0    1    2   11    0    7   53    2
#>  [575]    1    1    0    0    2    0    5    6    5   18    4    0    0    0
#>  [589]    0    0    2    0    0    0    1    6    0    0   10    1    0    5
#>  [603]    1    0    4    9    0    1   16    0    0    1    0    3   13    1
#>  [617]  108    1    0    0   17    0    1    0   13    2   12    1    4    2
#>  [631]    0   14    1    4    3    0    2    3    1   11    1    0    1    0
#>  [645]    1    0    0    0    0    2    0    7    0    5    7    0    1    1
#>  [659]    2    0    1  632    3    0    3    1    0    0    1   10    0    0
#>  [673]    1    0    6    5    0    1    4    0    0    0    1    9    0    6
#>  [687]    2    7  169    1    1    1    4    1   11    0    0   13    0    3
#>  [701]    0    2    3    0    3    3    0    3    3    9    0    0    2    0
#>  [715]    7    2    5    0    9    3    3    0   63    6   12    5    0    1
#>  [729]    4    0    4    8    0    0    0    6    4    0   51   12    0    1
#>  [743]    2    2    0    0   10    0   17    2    0    8    0    4    0    0
#>  [757]    8    4    7    3   10    3    3    6    4    8    0    0    0    0
#>  [771]    1    0   10    0    5    0    0    0    1 1143    2   20    1    1
#>  [785]    5    0    0    0    0    0   22   20    6    5    4    0    2    0
#>  [799]    6    0    0    0    6    1    4    0   11    0    0    0   12    2
#>  [813]    0    0    6    6    0   69    4    1    1    0    0    4    5   53
#>  [827]    0    2    0    5    1    5   28    0    0    4   11    5    6    0
#>  [841]    0    2    0    1   55    6    0    0    0    1   68    0    3    1
#>  [855]    7    1    1    0    0    3    1   12   53    1    2   51    4    2
#>  [869]   16    0   73   10    0   16    4    8    2    1   30    0    0   12
#>  [883]   51    0    3    0    1    0    3    2    0    3    0    5    1    7
#>  [897]    4    3    0    0    0    1    7    0   10    0   23    0   14    1
#>  [911]    1    2    5    9  164    1   14    3    0   68    9    0    6    0
#>  [925]    0    0    0    2   18    7    4    4    0    0   20    0    0    0
#>  [939]    0    0    0  112    2    0    1    4    2   11    3    0   76    0
#>  [953]    5    8   10    0    6    0    2    0    0    0    0    7    3    2
#>  [967]   20    0    3    0   10    7   73   54   86    0    0    0   11    2
#>  [981]    0    3   18   13    8   19    0    0   12   75    0    1    6    4
#>  [995]    2    1    1    7    0    1
# }
```
