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
1000\\, 100 replicates, the true model, 90% intervals; round 13i,
`dev/round13i`), the percentile intervals covered 0.84 on average over
the 13 coefficients: about nominal for the count component, 0.76–0.82
for the zero and extreme-value intercepts and slopes. The cause is
mostly the replicates, not the interval: each starts at the full-sample
estimate and stops at `max.diff.par`, which in the mixing directions is
before it has moved far enough, so the bootstrap spread is 75–82% of the
estimator's. The shortfall grows with \\n\\: at \\n = 3000\\ the spread
was 65–75% and mean coverage 0.82. More replicates (500) changed
nothing, and neither did a tighter full-sample fit or a fresh
\\C\_{EV}\\ search in each replicate beyond what converging the
replicates does. Replicates run to `max.diff.par / 10` restored the
spread (ratio 0.91–1.02) and raised mean coverage to 0.86 (percentile)
and 0.89 (normal), 0.87 and 0.90 at \\n = 3000\\, at about three times
the bootstrap time; `max.diff.par / 100` gained nothing more. To get
them, pass `control = evinf_control(max.diff.par = ...)` to
[`evzinb()`](evzinb.md) (the default is `1e-2`); this also tightens the
full-sample fit. The Pareto intercept's remaining shortfall is a
finite-sample bias of the estimator (+0.08, 0.4 standard errors), which
no interval type removes. `"normal"` covered best, with default and with
tightly converged replicates; `"basic"` and `"bc"` did not improve on
`"percentile"`. With a thin extreme-value component (about 50 rows in
that state here), read the zero and extreme-value intervals as somewhat
too narrow.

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
