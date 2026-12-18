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
data(sim_evzinb)
# The profile needs no bootstrap replicates.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
c_profile(model)
#> # A tibble: 19 × 7
#>        c loglik converged min_alpha_pl n_ge_C capped abandoned
#>    <dbl>  <dbl> <lgl>            <dbl>  <int> <lgl>  <lgl>    
#>  1     4 -2478. FALSE           0.479     325 FALSE  TRUE     
#>  2     8 -2479. FALSE           0.487     168 FALSE  TRUE     
#>  3    12 -2475. FALSE           0.586     114 FALSE  TRUE     
#>  4    16 -2475. FALSE           0.635      89 FALSE  TRUE     
#>  5    20 -2472. FALSE           0.672      78 FALSE  TRUE     
#>  6    24 -2471. FALSE           0.520      65 FALSE  TRUE     
#>  7    31 -2464. TRUE            0.494      59 FALSE  FALSE    
#>  8    35 -2459. TRUE            0.478      56 FALSE  FALSE    
#>  9    37 -2455. TRUE            0.472      55 FALSE  FALSE    
#> 10    50 -2431. TRUE            0.481      54 FALSE  FALSE    
#> 11    51 -2443. TRUE            0.429      51 FALSE  FALSE    
#> 12    52 -2446. TRUE            0.363      49 FALSE  FALSE    
#> 13    54 -2505. FALSE           0.419      41 FALSE  TRUE     
#> 14    59 -2517. FALSE           0.357      35 FALSE  TRUE     
#> 15    64 -2525. FALSE           0.337      31 FALSE  TRUE     
#> 16    72 -2546. FALSE           0.388      25 FALSE  TRUE     
#> 17    81 -2562. FALSE           0.222      19 FALSE  TRUE     
#> 18    99 -2562. FALSE           0.0882     15 FALSE  TRUE     
#> 19   141 -2568. FALSE           0.0787     11 FALSE  TRUE     
# }
```
