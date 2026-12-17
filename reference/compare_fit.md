# Compare the extreme-value model against its plainer counterparts

For each compared model (`nb`, `zinb`, and any winsorized / razorized
variants) and each metric, computes the paired bootstrap difference
`evinf - compared` (so a negative median favours the extreme-value
model, matching Table B3 of the ISQ appendix), the proportion of
bootstraps in which the evinf model is better, and the number of
bootstrap pairs where both fits succeeded.

## Usage

``` r
compare_fit(
  comp,
  metrics = c("aic", "bic", "rmse", "rmsle"),
  exclude_degenerate = TRUE,
  ...
)

# S3 method for class 'evzinbcomp'
plot(
  x,
  metrics = c("aic", "bic", "rmse", "rmsle"),
  exclude_degenerate = TRUE,
  ...
)
```

## Arguments

- comp:

  An `evzinbcomp` object from [`compare_models()`](compare_models.md).

- metrics:

  Metrics to show.

- exclude_degenerate:

  Drop bootstrap replicates of the evinf model flagged degenerate
  (default `TRUE`); see the `alpha_floor` argument of
  [`evinf_control`](evinf_control.md). Excluded replicates are treated
  as missing rather than dropped, so the pairing with the compared
  models' replicates is preserved.

- ...:

  Unused.

- x:

  An `evzinbcomp` object.

## Value

A tibble of class `evinf_compare_fit` with columns `model`, `metric`,
`median_difference`, `prop_evinf_better`, `n_pairs`. `median_difference`
/ `prop_evinf_better` are `NA` for the `aic` / `bic` rows of a `*_razor`
or `*_winsor` slot (see Details); `n_pairs` is left as computed on the
returned object ([`print()`](https://rdrr.io/r/base/print.html) blanks
it for those rows instead, since a pair count next to an `NA` metric
reads like a bug).

## Details

The `aic` / `bic` rows are `NA` for a `*_razor` or `*_winsor` slot
(round8 0.5): a razorised fit is estimated on fewer observations than
the evinf model, and a winsorised fit is estimated on a different
outcome, so their AIC/BIC are not on the same scale as the evinf model's
and a difference between them is not meaningful. The RMSE / RMSLE rows
for those slots remain comparable, because out-of-bag error is always
computed against the raw (un-winsorised, un-razorised) outcome.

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
# init_theta starts glm.nb() near its estimate (about 0.29) rather than
# from a Poisson fit, which need not converge on every resample.
compare_fit(compare_models(model, init_theta = 0.3))
#> Paired bootstrap fit comparison (evinf - compared)
#>   negative median favours the extreme-value model
#> 
#>  model metric median_difference prop_evinf_better n_pairs
#>     nb    aic         -353.3000                 1       5
#>     nb    bic         -289.5000                 1       5
#>     nb   rmse           -0.2859                 1       5
#>     nb  rmsle           -0.1196                 1       5
#>   zinb    aic         -329.9000                 1       5
#>   zinb    bic         -285.8000                 1       5
#>   zinb   rmse           -0.2103                 1       5
#>   zinb  rmsle           -0.1208                 1       5
# }
```
