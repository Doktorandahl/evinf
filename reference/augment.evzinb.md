# Augment data with fitted values, residuals and state classification

Augment data with fitted values, residuals and state classification

## Usage

``` r
# S3 method for class 'evzinb'
augment(x, data = NULL, newdata = NULL, seed = NULL, ...)
```

## Arguments

- x:

  A fitted `evzinb` model.

- data, newdata:

  Data to augment. `newdata` takes precedence over `data` when both are
  given (the broom convention); both default to `NULL`, in which case
  the model's own estimation data is used.

- seed:

  Optional seed for the randomized quantile residual (`.resid`); see
  `residuals(type = "quantile")`.

- ...:

  Unused.

## Value

`data`/`newdata` (or the estimation data) with columns appended:
`.fitted` (the `predict(type = "harmonic")` point prediction),
`.prob_zero`/`.prob_count`/`.prob_evi` (prior state probabilities –
[`augment.evinb()`](augment.evinb.md) has no zero state, so `.prob_zero`
is dropped there) and `.state` (the MAP prior state, from
[`classify_states()`](classify_states.md)). When the response column is
present, three more columns are added: `.resid` (a seeded randomized
quantile residual, `residuals(type = "quantile")`),
`.post_zero`/`.post_count`/`.post_evi` (posterior state probabilities)
and `.post_state` (the MAP posterior state).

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
augment(model)
#> # A tibble: 1,000 × 14
#>        y     x1      x2    x3 .fitted .prob_zero .prob_count .prob_evi .state
#>    <dbl>  <dbl>   <dbl> <int>   <dbl>      <dbl>       <dbl>     <dbl> <fct> 
#>  1     1 -0.626  1.13       0    2.57     0.348        0.625    0.0270 count 
#>  2     0  0.184  1.11       1    6.57     0.312        0.615    0.0730 count 
#>  3     0 -0.836 -0.871      0    3.50     0.147        0.835    0.0181 count 
#>  4    12  1.60   0.211      0   11.5      0.228        0.673    0.0993 count 
#>  5     2  0.330  0.0694     1    8.49     0.204        0.725    0.0714 count 
#>  6     0 -0.820 -1.66       0    4.29     0.0995       0.885    0.0156 count 
#>  7     0  0.487  0.811      1    8.27     0.275        0.640    0.0857 count 
#>  8     2  0.738 -1.91       1   15.8      0.0780       0.858    0.0644 count 
#>  9     5  0.576 -1.25       0    8.51     0.122        0.836    0.0420 count 
#> 10     9 -0.305  0.998      0    3.20     0.330        0.637    0.0328 count 
#> # ℹ 990 more rows
#> # ℹ 5 more variables: .resid <dbl>, .post_zero <dbl>, .post_count <dbl>,
#> #   .post_evi <dbl>, .post_state <fct>
# }
```
