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

## Details

For an `evinf_family(ev = "gpd")` fit (round 15) five more rows follow:

- the scale \\\kappa_i\\ at its floor (`kappa_floor` in
  [`evinf_control`](evinf_control.md); a warning) for any exceedance \\y
  \ge C\_{EV}\\, the rows the bounds bind on (round 15b);

- the scale at its ceiling (`kappa_ceiling`; a note: the EV tail is then
  close to geometric) for any exceedance;

- rows below \\C\_{EV}\\ whose \\\kappa_i\\ lies outside
  `[kappa_floor, kappa_ceiling]` (a note, round 15b): they never enter
  the EV likelihood, so the bounds do not apply to them, and their scale
  is an extrapolation of the scale's covariates, which
  [`predict()`](https://rdrr.io/r/stats/predict.html) does not clamp;

- an EV-state mass at \\C\_{EV}\\, \\P(Y = C\_{EV} \mid EV) = 1 -
  (\kappa_i/(\kappa_i + 1))^{\alpha_i}\\, above 0.25 for any row (a
  note);

- a flat \\C\_{EV}\\ profile (a note): the candidates of the stored
  exact profile within 1.92 log-likelihood units of its maximum (the 95%
  profile-likelihood interval, \\\chi^2_1(0.95)/2\\) span more than a
  factor of 1.5 in \\C\_{EV}\\. Checked only when an exact profile is
  stored (`c_search = "profile"`, the default).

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
check_evinf(model)
#> evinf diagnostic report
#>   6 checks, 0 warnings, 0 notes
#> 
#> [ok]     EM converged                                      
#>          The EM algorithm converged.
#> [ok]     C_EV profile converged (convergence phase)        
#>          The C_EV profile settled within max.c.iter.
#> [ok]     C_EV profile converged (warm-up phase)            
#>          The warm-up phase settled within max.c.iter.
#> [ok]     C_EV on candidate-grid boundary                   
#>          The fitted C_EV lies inside the candidate range.
#> [ok]     Fitted Pareto shape (alpha_pl) not collapsed      
#>          min(alpha_pl) = 0.485, above the floor.
#> [ok]     Bootstrap replicates usable                       
#>          5 usable of 5 (0 failed, 0 degenerate).
# }
```
