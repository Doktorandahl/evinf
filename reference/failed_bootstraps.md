# Inspect the bootstrap replicates that failed or came out degenerate

Bootstrap fits that error are kept as `try-error` objects rather than
discarded; fits that converge but whose extreme-value tail is so heavy
that summaries from them are effectively unbounded are flagged
*degenerate* (see `alpha_floor` in [`evinf_control`](evinf_control.md)).
This returns both, which are useful diagnostics (e.g. a resample with a
singular design, or one whose Pareto shape collapsed).

## Usage

``` r
failed_bootstraps(object)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` model.

## Value

A tibble with columns `id`, `type` (`"error"`, `"degenerate"` or
`"not_converged"` – round10 G.3: a replicate that ran without erroring
and isn't degenerate, but whose `converge` is `FALSE`, was previously
invisible here), `message` (the error text, the degeneracy reason, or
`NA` for `"not_converged"` – see `n_em_steps`/`c_converged`/
`c_warmup_capped` there instead) and, for `"not_converged"` rows,
`n_em_steps`, `c_converged`, `c_warmup_capped` (`NA` for
`"error"`/`"degenerate"` rows); zero rows when every replicate is usable
and converged.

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
failed_bootstraps(model)
#> # A tibble: 0 × 6
#> # ℹ 6 variables: id <chr>, type <chr>, message <chr>, n_em_steps <int>,
#> #   c_converged <lgl>, c_warmup_capped <lgl>
# }
```
