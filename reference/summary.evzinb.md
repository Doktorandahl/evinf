# EVZINB summary function

EVZINB summary function

## Usage

``` r
# S3 method for class 'evzinb'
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

  an EVZINB object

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

An EVZINB summary object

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
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here. The ascent, and the tolerance
# before round 13j (max.diff.par = 0.01; the default is 1e-3, see
# ?evinf_control), keep this example fast.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
                boot_seed = 1, control = evinf_control(c_search = "ascent",
                                                       max.diff.par = 0.01))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
summary(model)
#> EVZINB model summary
#> ====================
#> 
#> Count component (negative binomial)
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)  1.10119    0.03187   34.552     <0.2
#> x1           0.48397    0.02022   23.938     <0.2
#> x2          -0.32362    0.03291   -9.834     <0.2
#> x3           0.24437    0.04955    4.932     <0.2
#> 
#> Zero-inflation component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept) -1.22431    0.10259  -11.934     <0.2
#> x1           0.01431    0.07867    0.182     <0.2
#> x2           0.57127    0.07034    8.122     <0.2
#> x3          -0.09077    0.18182   -0.499     <0.2
#> 
#> Extreme-value inflation component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)  -3.0353     0.3189   -9.519     <0.2
#> x1            0.6670     0.1413    4.719     <0.2
#> x2            0.2739     0.1420    1.929      0.4
#> x3            0.4780     0.2919    1.638     <0.2
#> 
#> Pareto (extreme value) component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)  1.00505    0.13576    7.403     <0.2
#> x1          -0.24364    0.10510   -2.318     <0.2
#> x2           0.39879    0.08075    4.938     <0.2
#> x3          -0.24372    0.18429   -1.322     <0.2
#> 
#> ----------------------------------------
#> alpha_NB: 0.8639   C_EV: 50
#> Observations at or above C_EV: 54
#> Mean state proportions:  zero = 0.220   count = 0.725   evi = 0.055
#> Observations: 1000   Parameters: 18   df: 982
#> logLik: -2431   AIC: 4899   BIC: 4987   Converged: TRUE
#> Bootstraps: failed = 0, degenerate = 0
# }
```
