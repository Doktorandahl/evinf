# Log-likelihood profile over the candidate values of C_EV

Returns the log-likelihood evaluated at each candidate value of
\\C\_{EV}\\. Use it to judge whether \\C\_{EV}\\ is well identified and
whether the candidate range (`c.lim`) is wide enough.

## Usage

``` r
c_profile(object)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` object.

## Value

A tibble with columns `c` and `loglik`; under `c_search = "profile"`
also `converged` (the EM at that candidate stopped on its tolerance),
`min_alpha_pl` (the smallest fitted Pareto shape there) and `n_ge_C`
(observations at or above it). The attribute `"type"` is `"exact"` or
`"conditional"`.

## Details

Under the default `c_search = "ascent"` (see
[`evinf_control`](evinf_control.md)) this is the *conditional* profile
from the final EM iteration: every other parameter is held at its final
estimate, so it shows only how \\C\_{EV}\\ trades off given those
estimates. Under `c_search = "profile"` it is the *exact* profile: at
each candidate searched, the EM was run to convergence, so the
log-likelihood is maximised over every other parameter. Only the
candidates the search evaluated are included.

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 3 of 5 bootstrap replicates; consider widening c.lim.
c_profile(model)
#> # A tibble: 9 × 5
#>       c loglik converged min_alpha_pl n_ge_C
#>   <dbl>  <dbl> <lgl>            <dbl>  <int>
#> 1    30  -263. TRUE       0.000000148     20
#> 2    50  -263. TRUE       0.591           19
#> 3    58  -262. TRUE       0.595           18
#> 4    65  -262. TRUE       0.0108          17
#> 5    74  -261. TRUE       0.279           16
#> 6    75  -263. TRUE       0.371           15
#> 7   153  -253. TRUE       1.29            13
#> 8   170  -251. TRUE       1.64            12
#> 9   173  -255. TRUE       0.228           11
# }
```
