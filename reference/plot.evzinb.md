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
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
plot(model, type = "coefficients")

plot(model, type = "prediction", variable = "x1")

# }

# \donttest{
data(hks)
# The default C_EV search (c_search = "profile") takes about 30 s on hks
# without a parallel plan (see ?evinf_control); the ascent keeps this fast.
# c.lim narrows its candidates to a range around the profile maximum
# (C_EV = 98), where the ascent finds it.
hks_mod <- evzinb(osvAll ~ troopLag + lntpop + brv_AllLag_log,
                  data = hks, n_bootstraps = 2, boot_seed = 1, multicore = FALSE,
                  control = evinf_control(c_search = "ascent",
                                        c.lim = c(60, 150), max.diff.par = 0.01))
plot(hks_mod, type = "prediction", variable = "troopLag")

# }
```
