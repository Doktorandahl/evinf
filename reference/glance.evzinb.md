# EVZINB and EVINB glance functions

EVZINB and EVINB glance functions

## Usage

``` r
# S3 method for class 'evzinb'
glance(x, ...)
```

## Arguments

- x:

  An EVZINB or EVINB object

- ...:

  Further arguments to be passed to glance()

## Value

A one-row tibble of goodness-of-fit statistics: number of observations
and parameters, family (round9 E.0, e.g. "nbinom/mixture" or
"poisson/mixture"), followed, for an `evinf_family(ev = "gpd")` fit only
(round 15 F4), by `ev_family` (`"gpd"`) and `min_kappa_ratio`/
`max_kappa_ratio`, the range of \\\kappa_i / C\_{EV}\\ over the
exceedances \\y_i \ge C\_{EV}\\, the rows the scale bounds bind on
(round 15b; the fit stores the range over every row as
`$min_kappa_ratio_all`/`$max_kappa_ratio_all`) (a Pareto fit's row has
no such columns; its \\\kappa_i / C\_{EV}\\ is 1), alpha_NB (NA when the
family has none, round9 E.1), C_EV, AIC, BIC, log-likelihood, whether
the EM algorithm converged (`converged`) and whether the C_EV profile
settled within `max.c.iter` (`c_converged`; `NA` for a model fitted
before this field existed), the number of EM steps, the number of
observations at or above C_EV, the smallest fitted Pareto shape
(`min_alpha_pl`; see `alpha_pl_floor` in
[`evinf_control`](evinf_control.md)), `sum_weights` (round9 D.2: the sum
of `weights =`, equal to `nobs` for an unweighted fit – this, not
`nobs`, is what `aic`/`bic` and the model's degrees of freedom are
computed from), and, for a bootstrapped model, the bootstrap replicate
counts (`NA` otherwise): `n_bootstraps` (usable), `n_failed_bootstraps`,
`n_degenerate_bootstraps` — these three partition the number of
replicates requested (see [`evinf_control`](evinf_control.md) for
"degenerate") — and `n_c_on_boundary`, the number of replicates whose
C_EV landed on a candidate-grid endpoint (informational, not counted as
degenerate); `oob_fraction_mean`/`oob_fraction_min`/ `oob_fraction_max`
(round10 0.9), the mean/min/max of each usable replicate's out-of-bag
row fraction (`NA` without bootstraps) – most informative for the block
schemes, where overlapping blocks change how much of the data a
replicate leaves out; `n_starts`/ `n_starts_at_best` (round10 G.1, `NA`
for `n_starts <= 1`), how many perturbed starts were tried and how many
of them reached the winning log-likelihood (within 1e-4);
`median_boot_em_steps`/ `n_boot_c_capped` (round10 G.3, `NA` without
bootstraps), the median EM step count across usable replicates and how
many had their C_EV profile hit `max.c.iter` without settling in either
phase.

## See also

[`glance`](https://generics.r-lib.org/reference/glance.html)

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
glance(model)
#> # A tibble: 1 × 25
#>    nobs sum_weights  npar family    alpha parameter   aic   bic logLik converged
#>   <int>       <dbl> <int> <chr>     <dbl>     <dbl> <dbl> <dbl>  <dbl> <lgl>    
#> 1  1000        1000    18 nbinom/m… 0.864        50 4899. 4987. -2431. TRUE     
#> # ℹ 15 more variables: c_converged <lgl>, n_above_c <int>, n_em_steps <int>,
#> #   min_alpha_pl <dbl>, n_bootstraps <int>, n_failed_bootstraps <int>,
#> #   n_degenerate_bootstraps <int>, n_c_on_boundary <int>,
#> #   oob_fraction_mean <dbl>, oob_fraction_min <dbl>, oob_fraction_max <dbl>,
#> #   n_starts <int>, n_starts_at_best <int>, median_boot_em_steps <int>,
#> #   n_boot_c_capped <int>
# }
```
