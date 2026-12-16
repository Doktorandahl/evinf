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
data(genevzinb2)
model <- evzinb(y~x1+x2+x3,data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 2 of 5 bootstrap replicates; consider widening c.lim.
print(model)
#> 
#>  Fitted EVZINB model (nbinom count, mixture zero) with formulas: 
#>  NB:     y ~ x1 + x2 + x3
#>  ZI:     y ~ x1 + x2 + x3
#>  EVI:    y ~ x1 + x2 + x3 
#>  Pareto: y ~ x1 + x2 + x3 
#>  ______ 
#>  Converged:                      TRUE 
#>  C_EV:                           170 
#>  Candidate range for C_EV:       [30, 173]  (data-driven) 
#>  Observations at or above C_EV:  12 
#>  Parameters:                     18 
#>  Bootstraps (failed, degenerate): 2 (0, 3)
#>    (call failed_bootstraps() for the details)
#>  Note: C_EV reached the boundary of the candidate range in 2 of 5 bootstrap replicates.
# }
```
