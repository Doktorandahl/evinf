# Prior and posterior state classification

For each observation, returns the prior state probabilities (from the
inflation components) and, for the estimation data, the posterior state
probabilities (responsibilities), together with the maximum-a-posteriori
state under each.

## Usage

``` r
classify_states(
  object,
  rule = c("map", "threshold"),
  threshold = 0.5,
  newdata = NULL
)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` model.

- rule:

  `"map"` (assign to the most probable state) or `"threshold"` (assign
  only when the top probability exceeds `threshold`, otherwise `NA`).

- threshold:

  Threshold for `rule = "threshold"`.

- newdata:

  Optional data. Prior probabilities are always available; posterior
  probabilities need the response column and are `NA` otherwise.

## Value

A tibble with `prior_zero` / `prior_count` / `prior_evi`, `posterior_*`,
`map_prior`, `map_posterior` (factors with levels `zero`, `count`,
`evi`) and `y`.

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 1 of 5 bootstrap replicates; consider widening c.lim.
classify_states(model)
#> # A tibble: 100 × 9
#>    prior_zero prior_count prior_evi posterior_zero posterior_count posterior_evi
#>         <dbl>       <dbl>     <dbl>          <dbl>           <dbl>         <dbl>
#>  1      0.441       0.382    0.177           0            1                0    
#>  2      0.738       0.227    0.0351          0.999        0.00150          0    
#>  3      0.524       0.326    0.150           0.999        0.000910         0    
#>  4      0.666       0.288    0.0455          0.878        0.122            0    
#>  5      0.629       0.313    0.0585          0            0.323            0.677
#>  6      0.392       0.457    0.151           0            1                0    
#>  7      0.416       0.336    0.248           0.980        0.0200           0    
#>  8      0.332       0.395    0.273           0            0.0403           0.960
#>  9      0.454       0.398    0.148           0            1                0    
#> 10      0.650       0.272    0.0779          0.988        0.0119           0    
#> # ℹ 90 more rows
#> # ℹ 3 more variables: map_prior <fct>, map_posterior <fct>, y <dbl>
# }
```
