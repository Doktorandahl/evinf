# Confidence intervals for an evzinb / evinb model

Confidence intervals for an evzinb / evinb model

## Usage

``` r
# S3 method for class 'evzinb'
confint(
  object,
  parm,
  level = 0.95,
  type = c("percentile", "approx"),
  exclude_degenerate = TRUE,
  ...
)

# S3 method for class 'evinb'
confint(
  object,
  parm,
  level = 0.95,
  type = c("percentile", "approx"),
  exclude_degenerate = TRUE,
  ...
)
```

## Arguments

- object:

  A fitted model with bootstraps.

- parm:

  Which parameters (names as in `coef(object)`); default all.

- level:

  Confidence level.

- type:

  `"percentile"` (bootstrap percentile intervals, the default) or
  `"approx"` (`estimate +/- qnorm() * sqrt(diag(vcov))`).

- exclude_degenerate:

  Drop bootstrap replicates flagged degenerate (default `TRUE`); see
  [`evinf_control`](evinf_control.md).

- ...:

  Unused.

## Value

A two-column matrix.

## Examples

``` r
# \donttest{
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here; the ascent keeps this example fast.
m <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 25,
            boot_seed = 1, control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# the Pareto shape (alpha_nb) and the threshold (c_ev) are in coef()/confint()
confint(m, parm = c("count_x1", "alpha_nb", "c_ev"))
#>               2.5 %     97.5 %
#> count_x1  0.4282903  0.5848249
#> alpha_nb  0.7118854  1.0300157
#> c_ev     50.0000000 52.0000000
# }
```
