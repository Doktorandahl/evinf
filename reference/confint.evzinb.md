# Confidence intervals for an evzinb / evinb model

Confidence intervals for an evzinb / evinb model

## Usage

``` r
# S3 method for class 'evzinb'
confint(
  object,
  parm,
  level = 0.95,
  type = c("percentile", "basic", "normal", "bc"),
  exclude_degenerate = TRUE,
  ...
)

# S3 method for class 'evinb'
confint(
  object,
  parm,
  level = 0.95,
  type = c("percentile", "basic", "normal", "bc"),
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

  The interval, from the bootstrap draws \\\theta^\*\\ and the estimate
  \\\hat\theta\\; \\q_p\\ is the \\p\\ quantile of the draws and \\a =
  (1 - level)/2\\:

  `"percentile"` (the default)

  :   \\\[q_a, q\_{1-a}\]\\. Assumes a transformation exists that makes
      the estimator's distribution symmetric about the truth, with no
      bias.

  `"basic"`

  :   \\\[2\hat\theta - q\_{1-a}, 2\hat\theta - q_a\]\\. Assumes
      \\\hat\theta - \theta\\ is distributed as \\\theta^\* -
      \hat\theta\\; corrects a bias the draws reproduce, and doubles one
      the replicates add.

  `"normal"`

  :   \\\hat\theta \pm z\_{1-a} \cdot sd(\theta^\*)\\. Assumes a normal,
      unbiased estimator; uses only the draws' spread. `"approx"`, the
      earlier name, is accepted as a synonym.

  `"bc"`

  :   Bias-corrected percentile: \\\[q\_{p_1}, q\_{p_2}\]\\, \\p\_{1,2}
      = \Phi(2 z_0 \pm z\_{1-a})\\, \\z_0 = \Phi^{-1}\\ of the share of
      draws below \\\hat\theta\\ (a tie counts one half). Assumes a
      normalising transformation with a constant bias; no acceleration
      (BCa) term.

- exclude_degenerate:

  Drop bootstrap replicates flagged degenerate (default `TRUE`); see
  [`evinf_control`](evinf_control.md).

- ...:

  Unused.

## Value

A two-column matrix.

## Coverage

In a simulation on the `sim_evzinb` design (100 data sets of \\n =
1000\\, 100 replicates, the true model, 90% intervals; rounds 13i and
13j, `dev/round13i`, `dev/round13j`), the percentile intervals cover
0.86 on average over the 13 coefficients and the normal intervals 0.88;
at \\n = 3000\\, 0.87 and 0.90; with a 10% extreme-value share, 0.87 and
0.89. The count component is about nominal. The bootstrap spread of the
zero- and extreme-value-state coefficients is 90–102% of the estimator's
(83–102% at \\n = 3000\\, where that estimate has a Monte-Carlo error of
about 10%).

Before round 13j these intervals were narrower: each replicate starts at
the full-sample estimate and stopped once no parameter changed by more
than 0.01 in an EM step, which in the zero and extreme-value directions
is before it has moved far enough. The spread was then 76–82% of the
estimator's at \\n = 1000\\ and 65–79% at \\n = 3000\\, and mean
coverage 0.84 and 0.82 (percentile). The default `max.diff.par` is now
`1e-3` (see [`evinf_control`](evinf_control.md)); replicates then
recover 96–99% of the spread of replicates converged to `1e-4`, and
coverage equals theirs. `convergence = "loglik_rel"` recovers over 99%
at 1.35–1.45 times the default's bootstrap time. More replicates, a
fresh \\C\_{EV}\\ search in each replicate, or a tighter full-sample fit
add nothing.

What remains below nominal is mostly the Pareto intercept: the estimator
is biased upwards (+0.08 at \\n = 1000\\, 0.4 standard errors; +0.06 at
\\n = 3000\\), which no interval type removes; its percentile coverage
is 0.81 (0.72 at \\n = 3000\\). `"normal"` covers best overall;
`"basic"` and `"bc"` do not improve on `"percentile"`. With a thin
extreme-value component (about 50 rows in that state here), read the
zero and extreme-value intervals as somewhat too narrow.

For an `evinf_family(ev = "gpd")` fit, a replicate whose GPD scale ends
at `kappa_floor` or `kappa_ceiling` (see
[`evinf_control`](evinf_control.md)) is usable, but the bound truncates
the bootstrap distribution of the scale and shape coefficients. When
more than 10% of the usable replicates sit at a bound,
[`confint()`](https://rdrr.io/r/stats/confint.html),
`tidy(confint = "bootstrapped")`,
[`summary()`](https://rdrr.io/r/base/summary.html) and
`predict(type = "ev_params", confint = TRUE)` print a note naming the
bound and the share (round 15b).

## Examples

``` r
# \donttest{
data(sim_evzinb)
# The default C_EV search, c_search = "profile", guards against a local
# optimum but takes a second or two here; the ascent keeps this example fast.
# The default tolerance is kept: it is what calibrates the intervals (see
# Coverage). Use a few hundred replicates in an analysis.
m <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 15,
            boot_seed = 1, control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# the Pareto shape (alpha_nb) and the threshold (c_ev) are in coef()/confint()
confint(m, parm = c("count_x1", "alpha_nb", "c_ev"))
#>               2.5 %     97.5 %
#> count_x1  0.4555831  0.5791295
#> alpha_nb  0.7525976  1.1547371
#> c_ev     50.0000000 51.6500000
# }
```
