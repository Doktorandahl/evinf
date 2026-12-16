# Diagnostic report for a fitted evzinb / evinb model

A single report gathering the convergence and health checks otherwise
spread across [`print()`](https://rdrr.io/r/base/print.html),
[`glance()`](https://generics.r-lib.org/reference/glance.html) and
[`failed_bootstraps()`](failed_bootstraps.md): EM and
\\C\_{EV}\\-profile convergence, whether \\C\_{EV}\\ landed on a
candidate-grid boundary (full sample and across bootstrap replicates),
the smallest fitted Pareto shape against `alpha_pl_floor`, failed and
degenerate bootstrap replicates, start agreement (see `n_starts` in
[`evinf_control`](evinf_control.md)), and, for the block bootstrap
schemes, the out-of-bag row fraction.

## Usage

``` r
check_evinf(object)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` model.

## Value

A classed tibble (`"evinf_check"`) with columns `check`, `status`
(`"ok"`, `"note"` or `"warning"`) and `detail` (a one-line description,
with a suggestion for anything not `"ok"`).

## Examples

``` r
# \donttest{
data(genevzinb2)
model <- evzinb(y ~ x1 + x2 + x3, data = genevzinb2, n_bootstraps = 5)
#> evinf: using a data-driven candidate range for C_EV: [30, 173]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
#> Warning: C_EV equalled the upper candidate endpoint (173) in 1 of 5 bootstrap replicates; consider widening c.lim.
check_evinf(model)
#> evinf diagnostic report
#>   6 checks, 0 warnings, 2 notes
#> 
#> [ok]     EM converged                                      
#>          The EM algorithm converged.
#> [ok]     C_EV profile converged (convergence phase)        
#>          The C_EV profile settled within max.c.iter.
#> [ok]     C_EV profile converged (warm-up phase)            
#>          The warm-up phase settled within max.c.iter.
#> [note]   C_EV on candidate-grid boundary                   
#>          The fitted C_EV lies inside the candidate range. 1 of 5 bootstrap replicates landed on a boundary. 2 of 5 bootstrap replicates' C_EV lies on the edge of its search window -- the window may be too narrow; consider a larger c_profile_window, or c_profile_window = "auto".
#> [ok]     Fitted Pareto shape (alpha_pl) not collapsed      
#>          min(alpha_pl) = 1.64, above the floor.
#> [note]   Bootstrap replicates usable                       
#>          2 usable of 5 (0 failed, 3 degenerate) -- see failed_bootstraps() for the details. A high degenerate share signals a thin tail sample: few observations at or above C_EV in many resamples, too few to pin down the Pareto shape (consider a simpler formula_pareto).
# }
```
