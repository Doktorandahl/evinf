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
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 4 of 5 bootstrap replicates; consider widening c.lim.
state_table(model)
#> Prior x posterior state classification (counts)
#>        posterior
#> prior   zero count evi
#>   zero    55    19   4
#>   count    6     9   7
#>   evi      0     0   0
#> 
#> Row percentages
#>        posterior
#> prior   zero count  evi
#>   zero  70.5  24.4  5.1
#>   count 27.3  40.9 31.8
#>   evi                  
# }
```
