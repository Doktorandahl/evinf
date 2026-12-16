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
`min_alpha_pl` (the smallest fitted Pareto shape there), `n_ge_C`
(observations at or above it) and `capped` (the EM there stopped at the
search's `c_profile_maxit` cap, so its log-likelihood is a lower bound)
and `abandoned` (the EM there was stopped early, far below the best, see
`c_profile_abandon`; also a lower bound). The attribute `"type"` is
`"exact"` or `"conditional"`.

## Details

Under `c_search = "ascent"` (see [`evinf_control`](evinf_control.md))
this is the *conditional* profile from the final EM iteration: every
other parameter is held at its final estimate, so it shows only how
\\C\_{EV}\\ trades off given those estimates. Under the default
`c_search = "profile"` it is the *exact* profile: at each candidate
searched, the EM was run to convergence (or to the `c_profile_maxit`
cap), so the log-likelihood is maximised over every other parameter.
Only the candidates the search evaluated are included.

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
c_profile(model)
#> # A tibble: 9 × 7
#>       c loglik converged min_alpha_pl n_ge_C capped abandoned
#>   <dbl>  <dbl> <lgl>            <dbl>  <int> <lgl>  <lgl>    
#> 1    30  -265. FALSE           0.324      20 FALSE  TRUE     
#> 2    50  -263. TRUE            0.584      19 FALSE  FALSE    
#> 3    58  -262. TRUE            0.590      18 FALSE  FALSE    
#> 4    65  -262. FALSE           0.0107     17 FALSE  TRUE     
#> 5    74  -261. TRUE            0.280      16 FALSE  FALSE    
#> 6    75  -263. TRUE            0.363      15 FALSE  FALSE    
#> 7   153  -253. TRUE            1.30       13 FALSE  FALSE    
#> 8   170  -251. TRUE            1.64       12 FALSE  FALSE    
#> 9   173  -255. TRUE            0.229      11 FALSE  FALSE    
# }
```
