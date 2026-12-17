# EVINB print function

EVINB print function

## Usage

``` r
# S3 method for class 'evinb'
print(x, ...)
```

## Arguments

- x:

  A fitted evinb model

- ...:

  Not used

## Value

`x`, invisibly.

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
print(model)
#> 
#>  Fitted EVINB model (nbinom count, mixture zero) with formulas: 
#>  NB:     y ~ x1 + x2 + x3
#>  EVI:    y ~ x1 + x2 + x3 
#>  Pareto: y ~ x1 + x2 + x3 
#>  ______ 
#>  Converged:                      TRUE 
#>  C_EV:                           50 
#>  Candidate range for C_EV:       [3, 157]  (data-driven) 
#>  Observations at or above C_EV:  64 
#>  Parameters:                     14 
#>  Bootstraps (failed, degenerate): 5 (0, 0)
# }
```
