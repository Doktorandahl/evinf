# Goodness-of-fit map for `modelsummary`

Returns the `gof_map` that
[`modelsummary::modelsummary()`](https://modelsummary.com/man/modelsummary.html)
needs to label and format the goodness-of-fit rows produced by
[`glance.evzinb()`](glance.evzinb.md) /
[`glance.evinb()`](glance.evinb.md). The bundled data object
[`gm_evzinb`](gm_evzinb.md) is simply `gof_map_evinf()`.

## Usage

``` r
gof_map_evinf(extra = NULL)
```

## Arguments

- extra:

  Optional data frame / tibble of additional rows (columns `raw`,
  `clean`, `fmt`) to append, e.g. for a statistic added by a custom
  [`glance()`](https://generics.r-lib.org/reference/glance.html) method.

## Value

A tibble with columns `raw` (the
[`glance()`](https://generics.r-lib.org/reference/glance.html) column
name, unchanged), `clean` (the title-case row label in the table) and
`fmt` (default number of decimals). Rows: observations, parameters,
alpha_NB, C_EV, observations at or above C_EV, log-likelihood, AIC, BIC,
the usable / failed / degenerate bootstrap counts, the number of
bootstrap replicates with C_EV on the candidate-grid boundary, and
convergence (both of the EM loop and of the C_EV profile).

## Details

The coefficient table produced by
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) with
`component = "all"` has one row per coefficient *per component*.
[`modelsummary::modelsummary()`](https://modelsummary.com/man/modelsummary.html)
cannot render that with its default arguments (the same limitation it
has for
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html)); pass
`shape = term + y.level ~ model` together with
`gof_map = gof_map_evinf()`.

## Examples

``` r
gof_map_evinf()
#> # A tibble: 17 × 3
#>    raw                     clean                   fmt
#>    <chr>                   <chr>                 <dbl>
#>  1 nobs                    Observations              0
#>  2 npar                    Parameters                0
#>  3 alpha                   alpha_nb                  2
#>  4 parameter               C_EV                      0
#>  5 n_above_c               Obs. above C_EV           0
#>  6 logLik                  logLik                    2
#>  7 aic                     AIC                       1
#>  8 bic                     BIC                       1
#>  9 n_bootstraps            Usable bootstraps         0
#> 10 n_failed_bootstraps     Failed bootstraps         0
#> 11 n_degenerate_bootstraps Degenerate bootstraps     0
#> 12 n_c_on_boundary         C_EV on boundary          0
#> 13 converged               Converged                 0
#> 14 c_converged             C_EV profile settled      0
#> 15 ev_family               EV state                  0
#> 16 min_kappa_ratio         min kappa/C_EV            2
#> 17 max_kappa_ratio         max kappa/C_EV            2
gof_map_evinf(extra = data.frame(raw = "n_em_steps", clean = "EM steps",
                                 fmt = 0))
#> # A tibble: 18 × 3
#>    raw                     clean                   fmt
#>    <chr>                   <chr>                 <dbl>
#>  1 nobs                    Observations              0
#>  2 npar                    Parameters                0
#>  3 alpha                   alpha_nb                  2
#>  4 parameter               C_EV                      0
#>  5 n_above_c               Obs. above C_EV           0
#>  6 logLik                  logLik                    2
#>  7 aic                     AIC                       1
#>  8 bic                     BIC                       1
#>  9 n_bootstraps            Usable bootstraps         0
#> 10 n_failed_bootstraps     Failed bootstraps         0
#> 11 n_degenerate_bootstraps Degenerate bootstraps     0
#> 12 n_c_on_boundary         C_EV on boundary          0
#> 13 converged               Converged                 0
#> 14 c_converged             C_EV profile settled      0
#> 15 ev_family               EV state                  0
#> 16 min_kappa_ratio         min kappa/C_EV            2
#> 17 max_kappa_ratio         max kappa/C_EV            2
#> 18 n_em_steps              EM steps                  0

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
if (requireNamespace("modelsummary", quietly = TRUE) &&
    requireNamespace("broom", quietly = TRUE)) {
  modelsummary::modelsummary(
    model,
    shape = term + y.level ~ model,
    gof_map = gof_map_evinf()
  )
}
#> 
#> +-----------------------+---------+----------+
#> |                       | y.level | (1)      |
#> +=======================+=========+==========+
#> | (Intercept)           | zero    | -1.224   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.103)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | -3.035   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.319)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 1.101    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.032)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | 1.005    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.136)  |
#> +-----------------------+---------+----------+
#> | x1                    | zero    | 0.014    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.079)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.667    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.141)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 0.484    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.020)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | -0.244   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.105)  |
#> +-----------------------+---------+----------+
#> | x2                    | zero    | 0.571    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.070)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.274    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.142)  |
#> +-----------------------+---------+----------+
#> |                       | count   | -0.324   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.033)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | 0.399    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.081)  |
#> +-----------------------+---------+----------+
#> | x3                    | zero    | -0.091   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.182)  |
#> +-----------------------+---------+----------+
#> |                       | evi     | 0.478    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.292)  |
#> +-----------------------+---------+----------+
#> |                       | count   | 0.244    |
#> +-----------------------+---------+----------+
#> |                       |         | (0.050)  |
#> +-----------------------+---------+----------+
#> |                       | pareto  | -0.244   |
#> +-----------------------+---------+----------+
#> |                       |         | (0.184)  |
#> +-----------------------+---------+----------+
#> | Observations          |         | 1000     |
#> +-----------------------+---------+----------+
#> | Parameters            |         | 18       |
#> +-----------------------+---------+----------+
#> | alpha_nb              |         | 0.86     |
#> +-----------------------+---------+----------+
#> | C_EV                  |         | 50       |
#> +-----------------------+---------+----------+
#> | Obs. above C_EV       |         | 54       |
#> +-----------------------+---------+----------+
#> | logLik                |         | -2431.26 |
#> +-----------------------+---------+----------+
#> | AIC                   |         | 4898.5   |
#> +-----------------------+---------+----------+
#> | BIC                   |         | 4986.9   |
#> +-----------------------+---------+----------+
#> | Usable bootstraps     |         | 5        |
#> +-----------------------+---------+----------+
#> | Failed bootstraps     |         | 0        |
#> +-----------------------+---------+----------+
#> | Degenerate bootstraps |         | 0        |
#> +-----------------------+---------+----------+
#> | C_EV on boundary      |         | 0        |
#> +-----------------------+---------+----------+
#> | Converged             |         | TRUE     |
#> +-----------------------+---------+----------+
#> | C_EV profile settled  |         | TRUE     |
#> +-----------------------+---------+----------+ 
# }
```
