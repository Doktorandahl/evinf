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
data(genevzinb2)
model <- evzinb(y~x1+x2+x3,data=genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
summary(model)
#> EVZINB model summary
#> ====================
#> 
#> Count component (negative binomial)
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)   2.8063     0.5386    5.211     <0.3
#> x1            0.3985     0.4173    0.955     <0.3
#> x2            0.7760     0.2689    2.886     <0.3
#> x3            0.6586     0.7736    0.851      0.5
#> 
#> Zero-inflation component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)   0.5825     0.4112    1.417     <0.3
#> x1           -0.6412     0.5155   -1.244     <0.3
#> x2            0.6130     0.2972    2.063     <0.3
#> x3           -0.3749     0.5039   -0.744     <0.3
#> 
#> Extreme-value inflation component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept) -1.51817    6.16485   -0.246     <0.3
#> x1           1.00945    1.03643    0.974      0.5
#> x2          -0.47613    5.41976   -0.088      1.0
#> x3           0.07933    2.56228    0.031      1.0
#> 
#> Pareto (extreme value) component
#>             Estimate Std. Error approx t Pr(boot)
#> (Intercept)   1.6621     2.6959    0.617     <0.3
#> x1           -0.4590     0.4921   -0.933      1.0
#> x2            0.4303     1.2478    0.345      0.5
#> x3           -0.3808     1.5405   -0.247     <0.3
#> 
#> ----------------------------------------
#> alpha_NB: 1.047   C_EV: 170
#> Observations at or above C_EV: 12
#> Mean state proportions:  zero = 0.578   count = 0.314   evi = 0.108
#> Observations: 100   Parameters: 18   df: 82
#> logLik: -251.3   AIC: 538.5   BIC: 585.4   Converged: TRUE
#> Bootstraps: failed = 0, degenerate = 1
# }
```
