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
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
state_table(model)
#> Prior x posterior state classification (counts)
#>        posterior
#> prior   zero count evi
#>   zero    13     1   3
#>   count  266   666  51
#>   evi      0     0   0
#> 
#> Row percentages
#>        posterior
#> prior   zero count  evi
#>   zero  76.5   5.9 17.6
#>   count 27.1  67.8  5.2
#>   evi                  
# }
```
