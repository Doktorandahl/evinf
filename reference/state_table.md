# Cross-tabulate prior vs posterior state classification

Cross-tabulate prior vs posterior state classification

## Usage

``` r
state_table(object)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` model.

## Value

An object of class `evinf_state_table`: the `map_prior` x
`map_posterior` contingency table with row percentages.

## Examples

``` r
# \donttest{
data(sim_evzinb)
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
state_table(model)
#> Prior x posterior state classification (counts)
#>        posterior
#> prior   zero count evi
#>   zero    10     0   2
#>   count  190   745  52
#>   evi      1     0   0
#> 
#> Row percentages
#>        posterior
#> prior    zero count   evi
#>   zero   83.3   0.0  16.7
#>   count  19.3  75.5   5.3
#>   evi   100.0   0.0   0.0
# }
```
