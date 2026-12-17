# EVINB summary function

EVINB summary function

## Usage

``` r
# S3 method for class 'evinb'
summary(
  object,
  coef = c("original", "bootstrapped_mean", "bootstrapped_median"),
  standard_error = TRUE,
  p_value = c("bootstrapped", "approx", "both", "none"),
  bootstrapped_props = c("none", "mean", "median"),
  approx_t_value = TRUE,
  symmetric_bootstrap_p = TRUE,
  exclude_degenerate = TRUE,
  ...
)
```

## Arguments

- object:

  an EVINB object

- coef:

  Type of coefficients. Original are the coefficient estimates from the
  non-bootstrapped version of the model. 'bootstrapped_mean' are the
  mean coefficients across bootstraps, and 'bootstrapped_median' are the
  median coefficients across bootstraps

- standard_error:

  Should standard errors be computed?

- p_value:

  What type of p_values should be computed? 'bootstrapped' are
  bootstrapped p_values through confidence interval inversion. 'approx'
  are p-values based on the t-value produced by dividing the coefficient
  with the standard error. 'both' returns both.

- bootstrapped_props:

  Type of bootstrapped proportions of component proportions to be
  returned

- approx_t_value:

  Should approximate t-values be returned

- symmetric_bootstrap_p:

  Should bootstrap p-values be computed as symmetric (leaving alpha/2
  percent in each tail)? FALSE gives non-symmetric, but narrower,
  intervals. TRUE corresponds most closely to conventional p-values.

- exclude_degenerate:

  Drop bootstrap replicates flagged degenerate (default TRUE); see the
  alpha_floor argument of evinf_control().

- ...:

  Additional arguments passed to the summary function

## Value

An EVINB summary object

## Details

When `object` was fitted with `bootstrap = FALSE`, the bootstrap-based
quantities (standard errors, p-values, approximate t-values and
bootstrapped proportions) are unavailable; the summary then reports the
point estimates only, `n_failed_bootstraps` is `NA`, and a message is
emitted. Requesting bootstrapped coefficients for such a model is an
error.

A bootstrapped p-value is never reported below `1 / B`, where `B` is the
number of usable bootstrap replicates: with no draw crossing the
estimate, the true p-value could be anywhere in `[0, 1/B)`, so it is
floored at `1/B` rather than reported as exactly `0`.
[`print.summary.evzinb()`](print.summary.evzinb.md) /
[`print.summary.evinb()`](print.summary.evzinb.md) show this as
`"< 1/B"` (e.g. `"<0.01"` for 100 usable bootstraps) rather than the
default, misleadingly precise `"<2e-16"`.

## Examples

``` r
# \donttest{
data(sim_evinb)
model <- evinb(y~x1+x2+x3,data=sim_evinb, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
summary(model)
#> EVINB model summary
#> ===================
#> 
#> Count component (negative binomial)
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)  1.11577    0.04595   24.282     <0.2
#> x1           0.50527    0.02364   21.374     <0.2
#> x2          -0.33270    0.03396   -9.797     <0.2
#> x3           0.23911    0.07028    3.402     <0.2
#> 
#> Extreme-value inflation component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept) -3.28684    0.19832  -16.573     <0.2
#> x1           0.76217    0.05816   13.105     <0.2
#> x2           0.15246    0.11538    1.321      0.4
#> x3           0.59246    0.06070    9.760     <0.2
#> 
#> Pareto (extreme value) component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)  1.11011    0.14214    7.810     <0.2
#> x1          -0.23786    0.06559   -3.626     <0.2
#> x2           0.42520    0.11876    3.580     <0.2
#> x3          -0.26467    0.29167   -0.907      0.8
#> 
#> ----------------------------------------
#> alpha_NB: 0.7407   C_EV: 50
#> Observations at or above C_EV: 64
#> Mean state proportions:  count = 0.936   evi = 0.064
#> Observations: 1000   Parameters: 14   df: 986
#> logLik: -2715   AIC: 5458   BIC: 5527   Converged: TRUE
#> Bootstraps: failed = 0, degenerate = 0
# }
```
