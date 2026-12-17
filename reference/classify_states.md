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
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
classify_states(model)
#> # A tibble: 1,000 × 9
#>    prior_zero prior_count prior_evi posterior_zero posterior_count posterior_evi
#>         <dbl>       <dbl>     <dbl>          <dbl>           <dbl>         <dbl>
#>  1     0.348        0.625    0.0270          0               1                 0
#>  2     0.312        0.615    0.0730          0.686           0.314             0
#>  3     0.147        0.835    0.0181          0.413           0.587             0
#>  4     0.228        0.673    0.0993          0               1                 0
#>  5     0.204        0.725    0.0714          0               1                 0
#>  6     0.0995       0.885    0.0156          0.358           0.642             0
#>  7     0.275        0.640    0.0857          0.695           0.305             0
#>  8     0.0780       0.858    0.0644          0               1                 0
#>  9     0.122        0.836    0.0420          0               1                 0
#> 10     0.330        0.637    0.0328          0               1                 0
#> # ℹ 990 more rows
#> # ℹ 3 more variables: map_prior <fct>, map_posterior <fct>, y <dbl>
# }
```
