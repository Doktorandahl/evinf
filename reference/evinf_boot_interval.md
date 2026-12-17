# Bootstrap confidence interval from draws

Bootstrap confidence interval from draws

## Usage

``` r
evinf_boot_interval(theta_hat, draws, level, type = "percentile")
```

## Arguments

- theta_hat:

  The full-sample estimate: a number, or a vector with one element per
  column of `draws`.

- draws:

  The bootstrap draws: a vector (with a single `theta_hat`), or a matrix
  with one column per estimate.

- level:

  Confidence level.

- type:

  One of `"percentile"` (the quantiles of the draws), `"basic"`
  (\\2\hat\theta - q\\, the quantiles reflected about the estimate),
  `"normal"` (\\\hat\theta \pm z \cdot sd\\) or `"bc"` (bias-corrected
  percentile).

## Value

A two-column matrix (lower, upper), one row per estimate.

## Details

`"bc"`: \\z_0 = \Phi^{-1}(p_0)\\, \\p_0\\ the share of draws below
\\\hat\theta\\, a draw equal to it counting one half (so a parameter on
a discrete grid, such as `c_ev`, is not pushed to one side by ties);
\\p_0\\ is kept within \\\[1/(2B), 1 - 1/(2B)\]\\. The interval is the
draws' quantiles at \\\Phi(2 z_0 \pm z\_{1-a})\\. Quantiles are
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)'s default
(type 7), as before.
