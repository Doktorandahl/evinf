# Plots for evzinb / evinb models

Plots for evzinb / evinb models

## Usage

``` r
# S3 method for class 'evzinb'
plot(
  x,
  type = c("states", "prediction", "coefficients", "ppc", "ppc_quantiles", "trace"),
  variable = NULL,
  quantiles = c(0.5, 0.95),
  ...
)

# S3 method for class 'evinb'
plot(
  x,
  type = c("states", "prediction", "coefficients", "ppc", "ppc_quantiles", "trace"),
  variable = NULL,
  quantiles = c(0.5, 0.95),
  ...
)
```

## Arguments

- x:

  A fitted `evzinb` / `evinb` model.

- type:

  `"states"` - prior state probabilities over `variable`, faceted by
  state; `"prediction"` - harmonic-mean prediction with a bootstrap
  ribbon plus the requested quantiles over `variable` (log1p y axis);
  `"coefficients"` - bootstrap densities of each coefficient, faceted by
  component and term, with the point estimate marked; `"ppc"` -
  posterior predictive check: a binned observed-vs-expected frequency
  panel; `"ppc_quantiles"` - posterior predictive check on the tails:
  the observed sample quantiles for probabilities
  `c(0.5, 0.75, 0.9, 0.95, 0.99, 0.999)` against the median simulated
  quantile (with a 5-95% band across simulations) on `log1p` axes, with
  a 45-degree reference line; `"trace"` (round10 G.2, audit §5.10) - the
  log-likelihood (`$loglik_trace`) and \\C\_{EV}\\ (`$c_trace`) traces,
  in two stacked panels with the warm-up/convergence boundary marked
  (dashed line). With `evinf_control(n_starts > 1)`, every perturbed
  start's trace is overlaid in grey behind the winning start's, in black
  (traces are only stored per-start when `n_starts > 1`, to keep a
  single-start object the same size as before this type existed).

- variable:

  Covariate to vary (required for `"states"` and `"prediction"`).

- quantiles:

  Quantiles to draw for `type = "prediction"`.

- ...:

  Passed to [`predict_grid`](predict_grid.md).

## Value

A `ggplot` object.

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 1 of 5 bootstrap replicates; consider widening c.lim.
plot(model, type = "coefficients")

plot(model, type = "prediction", variable = "x1")
#> Warning: Removed 100 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).

# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") takes about 30 s on hks
# without a parallel plan (see ?evinf_control); the ascent keeps this fast.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log,
                  data = hks, n_bootstraps = 2, multicore = FALSE,
                  control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [20, 1802]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
#> Warning: The c.range contains more than 100 values. If the estimation is slow consider reducing the c-range with the c.lim argument of the function, or pruning the c-range using the prune.c.range argument.
plot(hks_mod, type = "prediction", variable = "troopLag")
#> Warning: Removed 100 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).

# }
```
