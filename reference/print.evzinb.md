# EVZINB print function

EVZINB print function

## Usage

``` r
# S3 method for class 'evzinb'
print(x, ...)
```

## Arguments

- x:

  A fitted evzinb model

- ...:

  Not used

## Value

`x`, invisibly.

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
print(model)
#> 
#>  Fitted EVZINB model (nbinom count, mixture zero) with formulas: 
#>  NB:     y ~ x1 + x2 + x3
#>  ZI:     y ~ x1 + x2 + x3
#>  EVI:    y ~ x1 + x2 + x3 
#>  Pareto: y ~ x1 + x2 + x3 
#>  ______ 
#>  Converged:                      TRUE 
#>  C_EV:                           50 
#>  Candidate range for C_EV:       [4, 141]  (data-driven) 
#>  Observations at or above C_EV:  54 
#>  Parameters:                     18 
#>  Bootstraps (failed, degenerate): 5 (0, 0)
# }
```
