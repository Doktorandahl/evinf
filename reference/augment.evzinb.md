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
model <- evzinb(y~x1+x2+x3, data=sim_evzinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
augment(model)
#> # A tibble: 1,000 × 14
#>        y     x1      x2    x3 .fitted .prob_zero .prob_count .prob_evi .state
#>    <dbl>  <dbl>   <dbl> <int>   <dbl>      <dbl>       <dbl>     <dbl> <fct> 
#>  1     1 -0.626  1.13       0    2.45     0.310        0.666    0.0249 count 
#>  2     0  0.184  1.11       1    6.48     0.290        0.639    0.0717 count 
#>  3     0 -0.836 -0.871      0    3.32     0.113        0.872    0.0155 count 
#>  4    12  1.60   0.211      0   11.4      0.217        0.684    0.0985 count 
#>  5     2  0.330  0.0694     1    8.36     0.179        0.752    0.0691 count 
#>  6     0 -0.820 -1.66       0    4.09     0.0719       0.915    0.0131 count 
#>  7     0  0.487  0.811      1    8.21     0.255        0.660    0.0847 count 
#>  8     2  0.738 -1.91       1   15.6      0.0623       0.877    0.0608 count 
#>  9     5  0.576 -1.25       0    8.28     0.0997       0.862    0.0385 count 
#> 10     9 -0.305  0.998      0    3.07     0.296        0.674    0.0306 count 
#> # ℹ 990 more rows
#> # ℹ 5 more variables: .resid <dbl>, .post_zero <dbl>, .post_count <dbl>,
#> #   .post_evi <dbl>, .post_state <fct>
# }
```
