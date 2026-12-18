# Changelog

## evinf 1.1.0

**For CRAN users coming from 0.8.10:** 1.1.0 is the first CRAN release
since 0.8.10. Version 1.0.0 was a GitHub-only milestone, so the
`# evinf 1.0.0` section below records everything else that changed since
0.8.10 (the C_EV search, the bootstrap schemes, the count and zero
families, prediction types, tidiers, diagnostics and the bug fixes).
This section lists what 1.1.0 adds on top of 1.0.0: a generalized Pareto
extreme-value state (`evinf_family(ev = "gpd")`). The default
(`ev = "pareto"`) fits exactly as 1.0.0 does.

### New features

- **`evinf_family(ev = "gpd")`: a generalized Pareto extreme-value
  state** (experimental; round 14 A). See the new section of
  [`?evinf_family`](../reference/evinf_family.md) for the model, how to
  read the scale, its bounds and its status.
  [`evinf_family()`](../reference/evinf_family.md) gains
  `ev = c("pareto", "gpd")`; `"pareto"` is the default and fits exactly
  as before. Under `"gpd"` the EV state above C_EV has survival function
  `(kappa / (y - C_EV + kappa))^alpha` with a scale
  `kappa_i = C_EV * exp(z_i' delta)`, modelled by the new
  `formula_scale` argument of [`evzinb()`](../reference/evzinb.md) and
  [`evinb()`](../reference/evinb.md) (default `~ 1`; it does not inherit
  `formula_nb`, and may carry an
  [`offset()`](https://rdrr.io/r/stats/offset.html)). It sits directly
  after `family` (round 15 0.1), so every argument from `formula_nb` to
  `family` keeps its 0.8.10 position: `data` is still the 5th argument
  of [`evzinb()`](../reference/evzinb.md). `delta = 0` is the Pareto
  model. The scale coefficients are the `scale_<term>` entries of
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html), and
  `coefficient_extractor(component = "scale")`.
  [`evinf_control()`](../reference/evinf_control.md) gains
  `init.Beta.Scale` and `kappa_floor` (default 0.1: no observation’s
  scale below 10% of C_EV).

  Round 14 B adds the distribution itself: `dgpd_disc()`, `pgpd_disc()`,
  `qgpd_disc()` and `rgpd_disc()` (internal, mirroring the discretised
  Pareto’s; at `kappa = C_EV` they are the Pareto exactly), and a C++
  likelihood whose log-pmf, gradient and Hessian keep near full double
  precision for counts up to 1e7, shapes in \[0.001, 50\] and scales
  from the floor to 1000 times C_EV (checked against 300-bit Rmpfr
  arithmetic).

  Round 14 C estimates it: the M-step takes one exact Newton step over
  the Pareto shape and scale coefficients together, never lets any
  observation’s scale fall below `kappa_floor` times C_EV, and records
  on the fit the range of `kappa / C_EV` and whether it ended at the
  floor (`$kappa_ratio_range`, `$kappa_at_floor`). Every C_EV search,
  bootstrap replicate and `n_starts` start carries the scale block.
  Starting from the Pareto model, a gpd fit’s log-likelihood is never
  below the Pareto fit’s at the same C_EV.

  **Round 15 Part 0** fixes what round 14’s validation found:

  - *The C_EV search under gpd* (0.2). A gpd fit’s scale is
    `kappa_i = C_EV * exp(z_i' delta)`, and round 14 carried `delta`, so
    `kappa / C_EV`, fixed whenever C_EV moved. The fitted scale depends
    strongly on C_EV, so this biased the search toward the C_EV the
    scale was fitted at: on hks every gpd specification selected C_EV =
    147, below its own value at 195, and the LR statistics against the
    Pareto fit were negative. Now every C_EV move of a gpd fit (the
    profile screen, the ascent’s C_EV update, the warm starts of the
    search and of bootstrap replicates) also tries keeping `kappa`
    itself fixed, and uses the better. A gpd profile search is also
    anchored at the Pareto ascent’s C_EV, so it never ends below it, and
    the selected C_EV is the argmax of the stored profile. On hks the
    gpd fits now select C_EV = 195, as the Pareto fit does.
    `ev = "pareto"` fits are unchanged.
  - *An upper bound on the scale* (0.3):
    `evinf_control(kappa_ceiling = 1e3)`. As `kappa -> Inf` with
    `alpha / kappa` fixed the GPD tends to a geometric (exponential)
    tail, which the model reaches only as a limit; on light tails, or
    with few exceedances, fits drifted toward it until `max.no.em.steps`
    and were flagged degenerate. The ceiling
    (`kappa_i / C_EV <= kappa_ceiling`; `Inf` disables it; since round
    15b on the exceedances only, see below) stops them near the limit:
    such fits are converged and usable, and record `$kappa_at_ceiling`,
    alongside `$min_kappa_ratio` and `$max_kappa_ratio`. On genevzinb2,
    17 of 20 gpd bootstrap replicates are usable (7 of 20 before), and
    the fit with them takes 0.5 s (6.3 s).
  - Bootstrap replicates whose scale coefficients exceed `coef_limit`,
    or are not finite, are flagged degenerate (0.4).

  [`evinf_bench_data()`](../reference/evinf_bench_data.md) gains
  `ev = "gpd"` and `scale` (round 14 D1) for simulating from the model;
  its default output is unchanged. `inst/sim/round14_gpd_sim.R` and
  `inst/sim/round14_hks.R` are the simulation and the hks comparison of
  round 14.

  **Round 15 Parts E to G** bring every function downstream of
  estimation to a gpd fit; no function refuses one any more.

  - *The predictive distribution* (E).
    [`evinf_pmf()`](../reference/evinf_pmf.md),
    [`evinf_cdf()`](../reference/evinf_pmf.md), every
    [`predict()`](https://rdrr.io/r/stats/predict.html) type (the
    quantiles, `"distribution"`, `"exceedance"`, `"draws"`, the states),
    [`classify_states()`](../reference/classify_states.md),
    [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
    [`residuals()`](https://rdrr.io/r/stats/residuals.html) use the
    generalized Pareto EV state. The means: the mean and median in
    closed form, the harmonic and geometric means by Gauss-Legendre
    quadrature, each reducing exactly to the Pareto closed form at
    `kappa = C_EV`.
  - **`predict(type = "ev_params")`** (E4) returns per row the EV
    state’s `alpha`, `kappa`, `kappa_ratio = kappa / C_EV`, and their
    extreme-value forms `xi = 1 / alpha` and `sigma = kappa / alpha`,
    with bootstrap intervals under `confint = TRUE`.
  - **`lr_test(restrict = "pure_pareto")`** (F1) tests the Pareto
    against the generalized Pareto (all scale coefficients zero).
    [`lr_test()`](../reference/lr_test.md) also takes scale variables,
    and never reports a negative statistic: when the Pareto fit reaches
    a higher log-likelihood than the gpd fit (a local optimum of the
    latter), the gpd model is refitted at the Pareto fit’s C_EV, from
    its estimates (column `gpd_refit`). In a null simulation the size at
    the nominal 5% was 0.070 (0.061 without the 1% of fits at
    `kappa_ceiling`); see [`?lr_test`](../reference/lr_test.md).
  - [`marginal_effects()`](../reference/marginal_effects.md), the
    marginaleffects and emmeans methods (F2, F3),
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
    (component `"scale"`, and the shares of replicates at the scale’s
    bounds),
    [`glance()`](https://generics.r-lib.org/reference/glance.html)
    (`ev_family`, `min_kappa_ratio`, `max_kappa_ratio`, for gpd fits
    only), [`summary()`](https://rdrr.io/r/base/summary.html) (a derived
    EV-state block: `alpha`, `kappa / C_EV`, `xi` and `sigma` over the
    rows) and [`print()`](https://rdrr.io/r/base/print.html) (F4) take
    gpd fits; [`gof_map_evinf()`](../reference/gof_map_evinf.md) and
    `gm_evzinb` gain the three rows.
    [`update()`](https://rdrr.io/r/stats/update.html) (new argument
    `formula_scale.`),
    [`add_bootstraps()`](../reference/add_bootstraps.md) and
    [`compare_models()`](../reference/compare_models.md) carry the gpd
    model (F5).
  - **[`check_evinf()`](../reference/check_evinf.md)** (G1) reports, for
    a gpd fit, the scale at `kappa_floor` (a warning) or at
    `kappa_ceiling` on the exceedances (since round 15b), an EV-state
    mass above 0.25 at C_EV, and a flat C_EV profile (the 95% profile
    set spans more than a factor of 1.5).
  - **`plot(type = "ev_survival")`** (G2) draws the exceedances’
    empirical survivor against the fitted EV-state survivor on log-log
    axes, for Pareto and gpd fits alike. `plot(type = "c_profile")` is
    [`plot_c_profile()`](../reference/plot_c_profile.md), which now
    overlays the Pareto model’s profile on a gpd fit’s.

  **Round 15b** settles where the scale bounds bind, and what users see
  when they do:

  - *The bounds bind on the exceedances only.* `kappa_floor` and
    `kappa_ceiling` now constrain the rows with `y >= C_EV`, the only
    rows with EV-state likelihood (in a bootstrap replicate, the
    resample’s rows, with multiplicity), at the C_EV of the fit in
    progress. Round 15 bounded every row, so a row below C_EV with an
    extreme scale covariate could put a fit at a bound: on hks with
    \`formula_scale = ~
    log1p(troopLag)`, every one of the 57% of usable bootstrap replicates at the ceiling got there through one to four rows below C_EV with the largest troop deployments, and in the simulations 92-98% of the replicates at a bound did.`\$kappa_at_floor\`,
    \`\$kappa_at_ceiling`,`\$min_kappa_ratio\`,
    \`\$max_kappa_ratio`and`glance()`'s columns describe the exceedances; new`\$min_kappa_ratio_all\`
    and
    \`\$max_kappa_ratio_all`cover every row.`predict()`does not clamp a row below C_EV whose scale lies outside the bounds (a covariate extrapolation);`check_evinf()\`
    counts such rows in a new note row. Intercept-only scales (the
    default) are unaffected.
  - *A note when bootstrap intervals are truncated at a bound.* When
    more than 10% of the usable replicates of a gpd fit sit at a scale
    bound, [`confint()`](https://rdrr.io/r/stats/confint.html),
    `tidy(confint = "bootstrapped")`,
    [`summary()`](https://rdrr.io/r/base/summary.html) and
    `predict(type = "ev_params", confint = TRUE)` say so, naming the
    bound and the share.
  - A gpd profile search whose Pareto anchor fails records
    `$pareto_anchor_failed = TRUE`, and a verbose fit says so.
  - [`?evinf_family`](../reference/evinf_family.md) gains what the
    coefficients mean (the scale as an accelerated-failure-time effect
    on the excess, the shape as the tail), the mean-excess reading of
    the scale intercept, the `xi > 0` restriction, the reason the jump
    at C_EV is kept, and a section on when to use `ev = "gpd"`.

- `genevzinb` and `genevzinb2` stay exported, superseded by `sim_evzinb`
  and `sim_evinb`, in 1.1.0; they are removed in 1.2.0 at the earliest
  (the 1.0.0 entry below said 1.1.0).

### Not implemented, by design

- **A covariate-dependent threshold.** C_EV is one value for all rows.
  The scale `kappa_i` takes covariates, which moves where each row’s
  tail settles into its power law without making the mixture’s state
  boundary depend on covariates.
- **A smooth-onset EV state.** The EV state keeps its jump at C_EV
  (positive mass at its lower edge, as in 1.0.0); it is not spliced onto
  the count state. See [`?evinf_family`](../reference/evinf_family.md).

### Bug fixes

- **A fit that runs to the EM step cap says why** (round 14 0.3). On
  data with no extreme tail or no excess zeros, a state the data do not
  support can drift slowly toward a boundary (the zero-state intercept
  toward `-Inf` on plain negative binomial data, the log-likelihood
  still rising by about 0.001 a step). The log-likelihood’s Hessian is
  then not negative definite, so the scaled stopping rule of round 13j
  cannot stop the fit, and it runs to `max.no.em.steps`. Such fits were
  already flagged degenerate, as “EM did not converge within
  max.no.em.steps”; the reason (`$degenerate_reason`,
  [`failed_bootstraps()`](../reference/failed_bootstraps.md)) now names
  the non-identified direction and the parameter still moving, e.g. “…
  and the zero-state coefficient x1 was still moving (-0.284 over the
  last 100 steps, now -0.615)”. On 400 rows of plain NB data, 2 of 20
  mixture bootstrap replicates do this (9 of 20 without the scaled rule;
  0 of 20 hurdle replicates either way).

## evinf 1.0.0

This is the first CRAN release since 0.8.10 (2024). 0.9.x, 0.10.0 and
0.11.0 were development versions that were never released to CRAN; their
NEWS sections are kept below, unmerged and unrewritten, as the
development record. Everything in this section is therefore, as far as
CRAN is concerned, a change since 0.8.10 – see `cran-comments.md` for
that framing. This round (round 11) closes the five release blockers
found in a post-round-10 CRAN- readiness review and prepares the package
for submission.

### Breaking changes

- **The M-step’s Pareto derivatives are exact by default** (round 14
  0.2). `evinf_control(pdf.pl.type)` defaults to `"exact"`, no longer
  `"approx"`. The likelihood was always the discretised Pareto pmf, but
  `"approx"` took the Pareto block’s Newton step from the continuous
  Pareto density, so the fit stopped short of the discrete MLE and added
  about +0.02 to the upward small-sample bias of the Pareto intercept
  (round 13j Part D). With `"exact"` default fits reach a higher
  log-likelihood: `sim_evzinb` (offset) -2351.6999 -\> -2351.6878,
  `sim_evinb` -2715.1892 -\> -2715.1723, `genevzinb2` -251.2637 -\>
  -251.2628, `hks` (three covariates) unchanged at -6107.6868, every one
  at the same `C_EV`; the Pareto intercept moves by -0.024 / -0.025 /
  -0.015 / +0.001. In the round-13j simulation (100 data sets of n =
  1000, the `sim_evzinb` design) the Pareto intercept’s bias falls from
  +0.080 to +0.060, and coverage of its 90% interval rises from 0.81 to
  0.83 (percentile) and 0.85 to 0.87 (normal); the slopes are unchanged
  within Monte Carlo error. Bootstrap replicates are also faster (16.2 s
  -\> 10.4 s per 100 in that design; 20 replicates of `sim_evzinb` 3.8 s
  -\> 2.7 s). `pdf.pl.type = "approx"` reproduces earlier fits. (See
  `dev/round14`.)

- **Default results change again: the EM converges further** (round
  13j). The default `evinf_control(max.diff.par)` is `1e-3`, no longer
  `0.01`. Bootstrap replicates start at the full-sample estimates and
  stopped at 0.01 before they had moved far enough in the zero- and
  extreme-value-state directions: in a simulation with 100 data sets of
  n = 1000 (the `sim_evzinb` design), their spread was 76-92% of the
  estimator’s, and 65-79% at n = 3000, so the intervals were too narrow
  and grew worse with

  14. Now replicates recover 96-99% of the spread of replicates
      converged to `1e-4`; mean coverage of 90% intervals rises from
      0.841 to 0.864 (percentile) and from 0.855 to 0.882 (normal) at n
      = 1000, and from 0.823 to 0.871 and 0.843 to 0.897 at n = 3000.
      Bootstrap time is 2.1-2.4 times, and full-sample time 1.15-1.45
      times, what it was. Default fits move slightly: `sim_evzinb`
      (offset) -2351.7025 -\> -2351.6999, `sim_evinb` -2715.1903 -\>
      -2715.1892, `hks` (three covariates) -6107.6875 -\> -6107.6868,
      every one at the same `C_EV`; the largest coefficient change is
      0.027 (`sim_evzinb` without the offset, zero-state intercept), and
      0.17 on the `hks` example model, in a barely identified
      extreme-value slope (`evi_policeLag`) at an unchanged
      log-likelihood (-5574.714). Replicates that run into a tail
      collapse are now more often flagged degenerate (`genevzinb2`, 20
      replicates: 16 usable, 17 before). (round13j B, see
      `dev/round13j`.)

- **New: `evinf_control(convergence = c("param_abs", "loglik_rel"))`**
  (round 13j). `"loglik_rel"` also requires
  `|dll| / (|ll| + 1) < loglik_rel_tol` (default `1e-8`): over 99% of
  the converged spread at 1.35-1.45 times the default’s bootstrap time.
  **A slow EM run also stops** once no parameter moves by more than
  `scaled_tol = 0.01` of its standard error, checked every
  `scaled_every = 100` steps from a numerical Hessian: on a nearly flat
  ridge (the [`?evzinb`](../reference/evzinb.md) hks example) the
  absolute rule alone sent 5 of 6 replicates to `max.no.em.steps`, where
  they were dropped. `max.diff.par = 0.01, scaled_every = 0` is the rule
  before 13j; a control object saved before 13j keeps it.

- **The EM’s line search runs along each block’s whole step** (round
  13j). The C++ M-step takes `no.m.bfgs.steps.*` Newton sub-steps per
  block, but returned only the last one as the step; when that block’s
  endpoint lowered the log-likelihood,
  [`em_step()`](../reference/em_step.md) searched from the old point
  along this last sub-step, which could point the other way. On `hks`
  with `c.lim = c(50, 200)` the ascent chose eta = -1, the end of
  `eta.int`, on all 9 of its searched steps among the first 20, and took
  242 EM steps; now 36, to the same maximum (`C_EV` = 98, -6107.7).
  Narrow-`c.lim` ascents on `hks` that used to stop on a ridge far below
  the maximum (`c(80, 120)`: `C_EV` = 80, -17947.9, flagged) now reach
  it (`C_EV` = 98, -6107.7). On default fits the search rarely runs and
  fits move in their last digits; on a near-Poisson fit the ascent no
  longer stays at the dispersion boundary (alpha_nb 0.005 -\> 0.19,
  log-likelihood -230.43 -\> -227.66). (round13j A1)

- **[`evinf_c_lim_legacy()`](../reference/evinf_c_lim_default.md)
  reproduces the old candidate range, not old fits bit-for-bit** (round
  13j). Through the line-search change above, the pre-13e recipe
  (`c_search = "ascent"`, `c.lim = evinf_c_lim_legacy(y)`, and now
  `max.diff.par = 0.01`) gives `genevzinb2` -254.0307 against -254.0339
  at the same `C_EV` = 184. (round13j A1)

- **The profile search never ends below its own ascent** (round 13j). It
  now always refits the ascent’s `C_EV` from the ascent’s estimates and
  keeps the better fit there. Before, if the refinement had already
  profiled that `C_EV` from a neighbour, it kept that fit: Poisson
  `sim_evzinb` ended at -2479.1964, below its ascent’s -2478.92; now
  -2478.9103, the Pareto intercept 0.065 higher. Other default fits are
  unchanged by this. (round13j A2)

- **A failed ascent restarts the profile search from a GLM start**
  (round 13j). If the search’s warm-start ascent ran from the default
  (all-zero) starting values and was flagged degenerate or did not
  converge, it is run again from a negative binomial GLM of the count
  block on the positive responses below the starting `C_EV`; the better
  ascent is kept and the fit records `$c_search_start = "glm"`. Handed
  13i’s ridge ascent on `hks` in `c(80, 120)`, the search used to end at
  `C_EV` = 80, -11814.5, unflagged; now `C_EV` = 98, -6107.7. No default
  fit changes. (round13j A3)

- **The per-future overhead probe is floored at 1 ms per round** (round
  13j). On the Windows CI runner it measured 0, so
  `c_profile_parallel_min = "auto"` never ran the search in-process
  there. Results are unaffected; only the choice of sequential or
  parallel. (round13j A4)

- **Default results change** (round 13e). `C_EV` is now found by the
  exact profile likelihood by default,
  `evinf_control(c_search = "profile")`, and no longer by the coordinate
  ascent of Randahl and Vegelius (2024), `c_search = "ascent"`. The
  ascent can stop at a local optimum in `C_EV`; on `genevzinb2` it gave
  `C_EV = 184` with log-likelihood -254.03, against `C_EV = 170` and
  -251.26 at the profile maximum. Fits with the default `control`
  therefore give different `C_EV`, coefficients and log-likelihoods than
  before, and take longer (round13e B1).

- **The data-driven `c.lim` is wider** (round 13e). With `c.lim = NULL`
  the candidates for `C_EV` now run from the median of the positive
  counts up to the largest observed value below the 10th-largest
  observation, `evinf_c_lim_default(y)`. They used to start at the 90th
  percentile, falling back to the 75th, which on `genevzinb2`
  (`[173, 263]`) and `hks` (`[209, 8586]`) excluded the maximum. The
  candidates are still the unique observed values: between two of them
  the likelihood is monotone in `C`, so searching them is exact. This
  applies to both searches (round13e B2).

- **To reproduce a fit from before round 13e**, restore both defaults.
  The old range is `evinf_c_lim_legacy(y)`, where `y` is the response of
  the rows the model uses:

  ``` r

  y <- model.response(model.frame(y ~ x1 + x2 + x3, genevzinb2))
  evzinb(y ~ x1 + x2 + x3, data = genevzinb2,
         control = evinf_control(c_search = "ascent",
                                 c.lim = evinf_c_lim_legacy(y)))
  ```

  This reproduces the earlier fits exactly, bootstrap replicates
  included (round13e B2).

- **Bootstrap replicates run the ascent by default** (round 13f):
  `evinf_control(c_boot_search = "ascent")`. Each replicate starts at
  the full-sample estimates, at the profile’s `C_EV`, and searches the
  whole full-sample `c.lim`. Round 13e’s default, `"window"`, profiled a
  window of candidates around the full-sample `C_EV` in each replicate;
  it barely changed the interval widths on `hks` and took 20 to 50
  minutes for 300 replicates, against 2.6 minutes for the ascent.
  `"window"` stays available (round13f B1).

- **Round 13f makes the default profile search cheaper.** The
  full-sample default fit on `hks` takes 9 seconds on 10 workers and 26
  seconds sequentially, against 57 and 191 seconds in round 13e. Its
  selected `C_EV` is unchanged on `genevzinb2`, `hks` and the benchmark
  data (170, 195 and 50); the log-likelihood of the final fit differs
  from round 13e’s by less than 0.01. The search fits now stop at
  `max.diff.par`, and only the best three candidates are re-fitted at
  `max.diff.par / 10` (round13f A1). A search fit takes at most
  `evinf_control(c_profile_maxit = 100)` EM steps; a fit stopped by that
  cap is flagged `capped` in [`c_profile()`](../reference/c_profile.md),
  and one within one log-likelihood unit of the best is continued to
  convergence before the best is selected (round13f A2). After 20 EM
  steps, a search fit more than `c_profile_abandon = 10` log-likelihood
  units below the best of the search’s previous stage, whose last 5
  steps closed less than 1% of that gap, is stopped and flagged
  `abandoned` in [`c_profile()`](../reference/c_profile.md) (round13f
  A3). The second coarse pass fits again only the coarse candidates
  within 5 log-likelihood units of the best and their neighbours
  (round13f A4). The refinement no longer fits every candidate around
  the best coarse points: two cheap conditional profiles over all
  candidates, one at the ascent’s estimates and one at the best coarse
  fit’s, pick the `c_profile_refine` best candidates each (now 5 by
  default, was 3 coarse points), and only those are fitted exactly
  (round13f A5). On `hks` the search evaluates 24 candidates instead of
  67.

### Bug fixes

- **[`update()`](https://rdrr.io/r/stats/update.html) keeps weights
  passed as a numeric vector** (round 13i). It refitted such a model
  unweighted, without a message (`genevzinb2` with weights
  `runif(n, 0.5, 2)`: log-likelihood -318.43 became -251.27, the
  unweighted fit’s). It now re-evaluates the `weights` expression where
  it is called, as it does `data`, and stops, naming the expression, if
  it cannot be found there (round13i C1).

- **An EM step no longer lowers the log-likelihood, and a fit that stops
  short says so** (round 13i). The fixed-`C_EV` EM searched each block’s
  step with the other blocks held, so the four steps together could
  lower the log-likelihood; such a step is now replaced by the best
  single-block step. Near `alpha_nb = 0`, the bound that keeps the
  dispersion positive also held back the count coefficients, and the EM
  declared convergence on a stalled fit; their part of the step is now
  searched on its own too. A fit that stops on `max.no.em.steps`, or
  ends below the log-likelihood of its starting values, is flagged
  degenerate (`$degenerate_reason`) and the full-sample fit warns;
  [`check_evinf()`](../reference/check_evinf.md) shows the reason. On
  `hks` with a narrow `c.lim` the ascent from the default starting
  values had stopped at log-likelihoods near -17 300 to -18 600,
  silently, against -6 108 at the profile maximum: `c(50, 200)` with
  `init.C = 98` now reaches it (`C_EV = 98`, -6107.73), and
  `c(80, 120)`, `c(70, 130)` and `c(90, 110)` warn. The default fits of
  `sim_evzinb`, `sim_evinb`, `genevzinb2` and `hks` are identical to
  round 13h. Other fits can change where a step used to lower the
  log-likelihood: on plain negative-binomial data with no extreme tail,
  the ascent used to step the dispersion below zero and keep its
  starting values (log-likelihood -1463.3, flagged); it now converges
  (-910.0), and the default profile fit, warm-started from it, ends at
  the same `C_EV` with log-likelihood -907.31 instead of -907.26
  (round13i C2).

- **`plot(type = "prediction")` no longer warns “Removed N rows …
  geom_ribbon()”** (round 13h). Its ribbon was mapped over the quantile
  series too, which carry no interval. It now covers the harmonic mean’s
  interval only. `predict_grid(confint = TRUE)` was not at fault
  (round13h A1).

- **[`update()`](https://rdrr.io/r/stats/update.html) works on
  [`compare_models()`](../reference/compare_models.md) competitors of a
  model fitted with `weights =` a numeric vector** (round 13h). The
  competitors’ calls named the reserved column `.evinf_weights`, which
  the user’s data does not have. They now show the user’s own `weights`
  expression, which [`update()`](https://rdrr.io/r/stats/update.html)
  re-evaluates where it is called, as it does `data` (round13h A2).

- **A verbose profile fit says where its search ran** (round 13h). The
  message named the plan’s workers even when the search then ran in the
  calling process (round13h C1).

- **The examples run in 38 s in all, none over 5 s** (round 13h; it was
  102 s). Most fit with `c_search = "ascent"`, which they say, with
  seeded bootstraps, and the
  [`compare_models()`](../reference/compare_models.md) examples pass
  `init_theta` so `glm.nb()` converges on every resample (round13h
  B1/B2).

- **[`compare_models()`](../reference/compare_models.md) results are
  30-50 times smaller** (round 13g). Each competitor replicate carried
  its fitting function and resampled data in `$call`, and (for `pscl`
  fits) `zeroinfl()`’s whole frame with its model frame in `$terms`; the
  model was also stored twice (`$evzinb`). On `genevzinb2` with 1000
  bootstraps a default comparison took 874 MB (138 MB as `.rds`) and one
  with all five families 7.4 GB; it now takes 26.5 MB (7 MB) and 157 MB
  (32 MB), and [`compare_models()`](../reference/compare_models.md) runs
  5-17 times faster on 10 workers. A competitor’s `$call` now names the
  function
  ([`pscl::zeroinfl`](https://rdrr.io/pkg/pscl/man/zeroinfl.html), …)
  and the data the model was fitted with, so
  [`update()`](https://rdrr.io/r/stats/update.html) on it refits on that
  data (on a winsorised or razorised competitor, pass
  `data = cmp$<name>$data`); its terms enclose the model formula’s
  environment; `cmp$evzinb` still returns the model. Coefficients,
  log-likelihoods and out-of-bag statistics are unchanged (round13g
  B1-B4).

- `c_search = "ascent"` no longer stops with “log-likelihood is NaN or
  infinite for all tested values of c” on data with no extreme tail
  (such as plain negative-binomial data under the wide default `c.lim`).
  When the log-likelihood is non-finite at every `C_EV` candidate, which
  happens when the NB dispersion steps below zero in the warm-up, the
  fit keeps its starting values, as the profile search already did. It
  is flagged with `$degenerate`, `$degenerate_reason` and
  `$c_profile_nonfinite`: a full-sample fit with a warning, and a
  bootstrap replicate is excluded from the summaries like any other
  degenerate replicate (round13f C1).

- A [`compare_models()`](../reference/compare_models.md) result stores
  the data its competitors were fitted to once, not on every competitor
  (round 13e stored a copy on each): the model’s own data, plus one copy
  each of the winsorised and razorised data in
  `attr(, "competitor_data")`. A competitor taken out with `$` or `[[`,
  as in `cmp$zinb`, gets its data back as `$data`, so
  [`predict()`](https://rdrr.io/r/stats/predict.html) without `newdata`
  works as before (round13f C3).

- The bootstrap runtime probe no longer throws its work away. It fits
  the first (up to four) replicates to project the runtime, and those
  replicates are now the first replicates of the run, with the same
  seeds and resamples; before, they were fitted again. Results are
  identical to a run without the probe (round13f C2).

- [`predict()`](https://rdrr.io/r/stats/predict.html) on a
  [`compare_models()`](../reference/compare_models.md) competitor
  (`zinbboot`, `zipboot`, `hurdleboot`, `nbboot`, `poissonboot`) without
  `newdata` works for formulas with transforms such as `sq(x1)` or
  `poly(x1, 2)`. It used to rebuild the design from the stored model
  frame, whose columns are already transformed: that failed for `sq(x1)`
  and was wrong for [`poly()`](https://rdrr.io/r/stats/poly.html). Each
  competitor now keeps the data it was fitted to, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) without `newdata`
  equals [`predict()`](https://rdrr.io/r/stats/predict.html) on that
  data (round13e C1).

- [`evzinb()`](../reference/evzinb.md) and
  [`evinb()`](../reference/evinb.md) accept formulas that use a variable
  that is not a column of `data`, such as `d` in `poly(x1, d)`. Every
  formula variable used to be looked up as a column, which failed. Only
  the variables that are columns are now taken from `data`; the rest
  resolve in the formula’s environment, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html). This applies to every
  component formula. The default `variables` of
  [`marginal_effects()`](../reference/marginal_effects.md), and the
  variables [`predict_grid()`](../reference/predict_grid.md) accepts,
  are likewise only the data columns (round13d).

- [`compare_models()`](../reference/compare_models.md) builds its
  zero-inflated, zero-inflated Poisson and hurdle competitor formulas in
  the environment of the model’s own formula, as the user’s call did,
  instead of in its own frame. That frame held the fitted evinf model
  with every bootstrap replicate, so each parallel chunk carried all of
  them (about 13 MB per chunk with 1000 bootstraps, now about 1.3 MB,
  nearly all of it the resample indices) and so did the returned
  comparison object, through the competitor fits’ `terms` (1.5 GB
  serialised with 1000 bootstraps, now 0.85 GB). Functions or objects a
  formula refers to from the user’s calling function (for example a
  transformation defined there) now also resolve in the competitor fits,
  where they used to fail. Estimates are unchanged (round13c).

- The bootstrap-parallel functions –
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`marginal_effects()`](../reference/marginal_effects.md),
  [`lr_test()`](../reference/lr_test.md),
  [`compare_models()`](../reference/compare_models.md),
  [`add_bootstraps()`](../reference/add_bootstraps.md) and the fits
  themselves ([`evzinb()`](../reference/evzinb.md),
  [`evinb()`](../reference/evinb.md), including `n_starts > 1`) – no
  longer have furrr scan every bootstrap object for globals before
  dispatching. That scan ran in the main process under every
  [`future::plan()`](https://future.futureverse.org/reference/plan.html),
  and made `predict(confint = TRUE)` with 1000 bootstraps take minutes.
  They also no longer ship every bootstrap replicate to every parallel
  chunk: the function sent to the workers used to carry the whole fitted
  object (about 52 MB per chunk for `predict(confint = TRUE)` with 1000
  bootstraps), and is now a few KB however many bootstraps there are.
  Results are unchanged (round13b).

- [`lr_test()`](../reference/lr_test.md) no longer crashes on R \< 4.4
  when restricting a variable that is a model component’s only term (a
  single-covariate model, or `formula_zi`/`formula_evi`/`formula_pareto`
  each carrying just one term). Round 11 believed this fixed and blamed
  a stale install, but it is R-version dependent:
  `formula_var_remover()`’s
  [`stats::drop.terms()`](https://rdrr.io/r/stats/delete.response.html)
  call goes through
  [`reformulate()`](https://rdrr.io/r/stats/delete.response.html) with a
  zero-length `termlabels` when every term of a component is dropped,
  which errors (“‘termlabels’ must be a character vector of length at
  least one”) on R \< 4.4; newer R tolerates it, which is why round 11’s
  own reproduction (run on R 4.5.2) did not reproduce the bug.
  `formula_var_remover()` now builds the emptied formula directly from
  the terms object in that case – keeping the response, every
  [`offset()`](https://rdrr.io/r/stats/offset.html) term, and the
  intercept setting – instead of relying on
  [`drop.terms()`](https://rdrr.io/r/stats/delete.response.html)’s
  version-dependent tolerance. `DESCRIPTION`’s declared `R (>= 4.1.0)`
  floor is unchanged; a CI job pinned to R 4.3 (the declared floor) now
  guards against this class of regression (round12 A1/A4). That same
  emptied-formula branch deparsed the response and each
  [`offset()`](https://rdrr.io/r/stats/offset.html) term at
  [`deparse()`](https://rdrr.io/r/base/deparse.html)’s default
  `width.cutoff = 60`, so a response or offset expression longer than
  that came back as a character vector of length \> 1 – a hard error
  from `vapply(..., character(1))` for a long offset, and both a wrong
  formula and the length \> 1
  [`formula()`](https://rdrr.io/r/stats/formula.html) deprecation
  warning (round10 audit0.10 §1.7) for a long response. Both sites now
  use `paste(deparse(x), collapse = ' ')`, matching the existing
  `deparse_rhs()` idiom in `R/zinb_comparison.R` (round13 A1).

- [`predict()`](https://rdrr.io/r/stats/predict.html) on a
  [`compare_models()`](../reference/compare_models.md) competitor
  (`$zinb`, `$zip`, or the new `$hurdle`) errored with “non-conformable
  arguments” whenever the fitted model’s zero-inflation/zero-hurdle
  formula differed from its count formula – the interesting case for a
  zero-inflated model, and the one most likely to appear in an applied
  example. `znb_formula_extractor()` returns separate count/zero
  formulas in that case, and `prob_from_znb()`/ `count_from_znb()` were
  dropping the intercept column from the resulting design matrix
  (`model.matrix(...)[,-1]`) while the fitted coefficients still
  included it, leaving the design matrix always one column short.
  Pre-existing, but only surfaced by round12’s new
  [`predict.hurdleboot()`](../reference/predict.hurdleboot.md) (round13
  B1).

- [`predict()`](https://rdrr.io/r/stats/predict.html) (and
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict_grid()`](../reference/predict_grid.md),
  [`marginal_effects()`](../reference/marginal_effects.md), and the
  `marginaleffects` `get_predict()` method) now validate `...`: an
  argument name that is not a known
  [`predict()`](https://rdrr.io/r/stats/predict.html) argument at all
  errors, naming the valid arguments for the requested `type`; a known
  argument that does nothing for the requested `type` (e.g. `threshold`
  with `type = "harmonic"`) warns instead of being silently ignored.
  Previously a typo, or an argument passed for the wrong `type`, was
  accepted silently and produced a default-argument result (round11 A5).

- `predict(confint = TRUE)` (and `pred = "bootstrap_median"`/
  `"bootstrap_mean"`) now errors clearly when every bootstrap replicate
  is unusable, instead of crashing with a confusing dplyr “column `id`
  not found” error (found while testing A4 on `hks`).

- Declared `marginaleffects (>= 0.22.0)` in `Suggests` and guarded the
  one affected test: `avg_predictions()`/`predictions()` with a
  model-specific `type` (`"quantile"`, `"states"`, `"exceedance"`)
  errors on `marginaleffects` older than 0.22.0, since older versions
  validate `type` against an internal dictionary that does not exempt an
  unregistered model class the way 0.22.0 on does (round11 A3).

- Removed `VignetteBuilder: quarto`, the `quarto` entry in `Suggests`,
  and `Config/Needs/website: quarto` until the JSS vignette actually
  ships – `R CMD build` failed outright without `quarto` installed, and
  `R CMD check --as-cran` reported a
  `VignetteBuilder`-without-a-prebuilt- index `NOTE` (round11 A2).

- Converted six Rd files’ example blocks from `\dontrun{}` to
  `\donttest{}` ([`?evzinb`](../reference/evzinb.md),
  [`?evinb`](../reference/evinb.md),
  [`?plot.evzinb`](../reference/plot.evzinb.md),
  [`?predict_grid`](../reference/predict_grid.md),
  [`?tidy.evzinb`](../reference/tidy.evzinb.md),
  [`?compare_models`](../reference/compare_models.md)), trimming
  `n_bootstraps` so `--run-donttest` stays fast (round11 B1).

- [`summary()`](https://rdrr.io/r/base/summary.html) no longer errors
  (“Repaired names have length 3 instead of length 1”) when exactly one
  bootstrap replicate is usable – found via `--run-donttest` on
  [`?evzinb`](../reference/evzinb.md)’s own example after the previous
  fix unhid it (round11 B1 follow-up).

### New features

- **Bootstrap interval types** (round 13i).
  [`confint()`](https://rdrr.io/r/stats/confint.html) takes
  `type = c("percentile", "basic", "normal", "bc")`, and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) (also for
  the [`compare_models()`](../reference/compare_models.md) competitors),
  `predict(confint = TRUE)` (every type, the competitors’ too),
  [`predict_grid()`](../reference/predict_grid.md) and
  [`marginal_effects()`](../reference/marginal_effects.md) take the same
  choice as `ci_type`. The percentile interval stays the default and its
  results are unchanged; `confint(type = "approx")` is `"normal"`.
  [`?confint.evzinb`](../reference/confint.evzinb.md) says what each
  type assumes and reports round 13i’s coverage study: 90% percentile
  intervals covered 0.84 on average on the `sim_evzinb` design, the zero
  and extreme-value coefficients 0.76-0.82, mostly because the
  replicates stop too close to the full-sample estimate (round13i B1).

- **New example data, `sim_evzinb` and `sim_evinb`** (round 13g). 1000
  draws each from an EVZINB and an EVINB model with known true
  parameters, documented in their help pages: covariates `x1`, `x2`
  (normal), `x3` (binary), a factor `g` with no effect, and an
  `exposure` for `offset(log(exposure))` in the count component. The
  data-generating process lives in code,
  `evinf_bench_data(scenario = "example")`, and `data-raw/` reproduces
  both data sets. Every example, the README and the pkgdown reference
  use them instead of `genevzinb2` (round13g A1-A5).

- [`evinf_bench_data()`](../reference/evinf_bench_data.md) gains
  `model = c("evzinb", "evinb")`, `scenario = c("bench", "example")`,
  `params` (overrides any true parameter) and `latent` (adds the true
  state). Its default `seed` is now `1`, so a call without a seed is
  reproducible; `seed = NULL` keeps the old behaviour.
  `evinf_bench_data(n, seed)` returns exactly what it did (round13g A1).

- **`genevzinb` and `genevzinb2` are superseded** by `sim_evzinb` and
  `sim_evinb` (round 13g). They stay in 1.0.0, documented as superseded,
  and will be removed in 1.1.0. Unlike the new data, they come with no
  record of how they were generated (round13g A6).

- When the runtime probe of a bootstrap run projects more than 10
  minutes for the remaining replicates,
  [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) give one message, even with
  `verbose = FALSE`: the projected time, the number of workers, the
  replicates’ `C_EV` search, and the ways to shorten the run (more
  workers through
  [`future::plan()`](https://future.futureverse.org/reference/plan.html),
  fewer bootstraps, and, when `c_boot_search = "window"` is in use,
  `c_boot_search = "ascent"`, with the speed-up measured on one
  replicate of this run). The projection under a parallel plan was about
  `min(4, workers)` times too short: the four probe replicates run at
  the same time there, and their wall time was divided by four before
  the projection divided by the workers (round13g D1).

- [`evinf_control()`](../reference/evinf_control.md) gains
  `c_profile_parallel_min`. When the warm-start ascent of
  `c_search = "profile"` was quick, the search runs in the calling
  process whatever the
  [`future::plan()`](https://future.futureverse.org/reference/plan.html):
  its fits are then too cheap for workers to pay off (on `genevzinb2`,
  10 workers were slower than one). The fits draw no random numbers, so
  the result is [`identical()`](https://rdrr.io/r/base/identical.html)
  either way (round13g C1). The default, `"auto"`, calls the ascent
  quick when it took less than 15 times the plan’s overhead per future,
  measured once per session and plan; a number is a fixed threshold in
  seconds (round 13g’s default was 0.05). Tied to the overhead, the
  choice no longer depends on the machine’s speed: `sim_evzinb`’s
  ascent, 0.053 s, sat at 0.05 (round13h C2).

- [`evinf_control()`](../reference/evinf_control.md) gains `c_search`.
  The default, `"ascent"`, is the existing algorithm, unchanged: EM
  steps at a fixed `C_EV` alternate with a grid update of `C_EV` that
  holds every other parameter fixed. That is coordinate ascent, and it
  can stop at a local optimum in `C_EV`, or at the edge of the
  data-driven `c.lim` when the optimum lies outside it (on `genevzinb2`,
  `C_EV = 184` with log-likelihood -254.03, against 170 and -251.27 at
  the best point). `c_search = "profile"` maximises the exact profile
  likelihood instead: the EM runs to convergence at about
  `c_profile_n = 15` quantile-spaced candidates, then at every candidate
  around the best `c_profile_refine = 3` of them, in parallel, and the
  full fit starts from the best point. With a data-driven `c.lim` it
  searches a wider range, from the median positive count. Bootstrap
  replicates profile only `c_profile_window = 5` candidates either side
  of the full-sample `C_EV`. [`c_profile()`](../reference/c_profile.md)
  and [`plot_c_profile()`](../reference/plot_c_profile.md) show the
  exact profile for these fits (round13d).

- `c_search = "profile"` warm-starts its search. An ascent fit runs
  first; every coarse-grid candidate starts from its estimates, and then
  again from the best coarse fit, keeping the better fit at each
  candidate. Each refinement interval is a continuation: its candidates
  run in order away from the better of its two coarse neighbours, each
  starting from the fit before it (round13e A2). The ascent’s own `C_EV`
  is profiled too, so the search never ends below the ascent. Started
  from the initial values, as before, the EM at a fixed `C_EV` far from
  the optimum could end well short of its maximum there (27.6
  log-likelihood units on `hks` at `C = 20`) (round13e A1). The
  fixed-`C_EV` fits inside the search stop at `max.diff.par`; the best
  three are then re-fitted at `max.diff.par / 10`, each from its own
  fit, and the best of them is selected, so that a near-tie is not
  decided by where each EM stopped. The final fit keeps `max.diff.par`
  (round13f A1; round 13e ran every search fit at `max.diff.par / 10`,
  which cost 2-4 times as much and never changed the selected `C_EV`).

- [`evinf_control()`](../reference/evinf_control.md) gains
  `c_boot_search`, which sets how bootstrap replicates search for `C_EV`
  under `c_search = "profile"`. The default, `"window"`, profiles the
  `c_profile_window` candidates either side of the full-sample `C_EV`
  (now 3 by default, 5 in round 13d), each from the full-sample
  estimates, and keeps the replicate’s final fit inside that window.
  `"ascent"` is the cheap alternative; it understates the bootstrap
  spread of `C_EV`, since the ascent tends to stay where it starts. Each
  replicate’s window is stored as `$c_window` (round13e B3). Round 13e
  also had `c_profile_window = "auto"`, a window sized from the flat
  part of the full-sample profile, with `c_window_delta` and
  `c_window_max`; it is removed again (round13f B2). It reproduced the
  window of 1 on `genevzinb2`, took 136 minutes for 300 `hks`
  replicates, and put about a third of the replicates on the window’s
  edge on both data sets.

- `n_starts > 1` under `c_search = "profile"`: the default start runs
  the profile search, and each perturbed start jitters the coefficients
  it found at the `C_EV` it chose and reruns the final fit from there,
  so `object$starts` holds one kind of fit. In round 13d the perturbed
  starts ran the ascent from a random `C_EV`. The kept fit carries the
  default start’s exact profile (round13e B4).

- A verbose fit under `c_search = "profile"` says, once, how many
  candidates it will profile and about how many fits that takes, and
  suggests
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  when a long search would run sequentially. The hks examples use the
  ascent: the default search takes about 30 seconds on hks without a
  parallel plan since round 13f (round13e B5).

- [`check_evinf()`](../reference/check_evinf.md)‘s “C_EV on
  candidate-grid boundary” row is now a note when more than 25% of the
  bootstrap replicates’ `C_EV` landed on a `c.lim` boundary (it was `ok`
  whenever the full-sample `C_EV` was inside). When the full sample or
  that many replicates are on a boundary, it suggests
  `c_search = "profile"` or a wider `c.lim` (round13d). It also counts
  the replicates whose `C_EV` ended on the edge of their bootstrap
  window, and is a note suggesting a larger `c_profile_window` or
  `"auto"` when that is more than a quarter of them (round13e B5).

- [`compare_models()`](../reference/compare_models.md) gains
  `hurdle_comparison`, a
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html)
  competitor (count distribution matching the fitted model’s own –
  negative binomial or Poisson – and `zero.dist = "binomial"`),
  defaulting to `TRUE` when the fitted model itself used
  `family = evinf_family(zero = "hurdle")` and `FALSE` otherwise;
  user-overridable either way, and not available for `evinb` objects (no
  zero-inflation component), matching `zinb_comparison`’s existing evinb
  guard. It is added *alongside* the existing ZINB/ZIP competitor rather
  than replacing it, so the comparison table answers both what the
  extreme-value state buys over the standard toolkit model and what it
  buys over the like-for-like hurdle. Comes with a `$hurdle` slot (class
  `hurdleboot`) with
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`glance()`](https://generics.r-lib.org/reference/glance.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`coefficient_extractor()`](../reference/coefficient_extractor.md)
  methods mirroring `zinbboot`, so it flows into
  [`compare_fit()`](../reference/compare_fit.md),
  [`oob_evaluation()`](../reference/oob_evaluation.md),
  [`print.evzinbcomp()`](../reference/print.evzinbcomp.md) and
  `modelsummary()` without special-casing; the winsorised/razorised
  variants get the same treatment as every other competitor.
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) fits its
  own zero-hurdle component on P(Y \> 0), the exact opposite sign
  convention from evinf’s own zero equation (P(zero state));
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html)/[`coefficient_extractor()`](../reference/coefficient_extractor.md)
  on the `$hurdle` slot report the zero component negated onto this same
  P(zero state) scale – point estimates and bootstrap draws alike, so
  standard errors, p-values and confidence intervals come out correctly
  too – so a `modelsummary()`-style table’s zero block reads directly
  against every other competitor’s, the one comparison the feature
  exists to make. `coef(cmp$hurdle$full_run)` still gives
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html)’s own,
  unnegated, coefficients. Documented in
  [`?compare_models`](../reference/compare_models.md),
  [`?evinf_family`](../reference/evinf_family.md),
  [`?print.evzinbcomp`](../reference/print.evzinbcomp.md) and
  [`?tidy.hurdleboot`](../reference/tidy.hurdleboot.md) (round12 B1,
  round13 C1).

- [`predict()`](https://rdrr.io/r/stats/predict.html)/[`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
  gain `clamp_alpha_pl` for `type = "explog"` (also reachable through
  `type = "all"`, [`predict_grid()`](../reference/predict_grid.md) and
  [`marginal_effects()`](../reference/marginal_effects.md)): `FALSE`
  (the default) uses the fitted `alpha_pl` as-is, exempt from the global
  `alpha_pl_floor` (which stays in force for `"harmonic"`/`"quantile"`),
  and warns when any value is below 0.1, since `C * exp(1 / alpha_pl)`
  is effectively undefined there and may be `Inf`; `TRUE` clamps at 0.1;
  a positive number clamps there instead. The clamp actually used is
  recorded as a `"clamp_alpha_pl"` attribute on the result. Previously
  the explog path silently ran through the (much tighter)
  `alpha_pl_floor`, producing an astronomically large but finite value
  instead of `Inf` (round11 A4).

## evinf 0.11.0

Implements audit §5.6 (offsets and weights), §5.5 (model families) and
§5.7 (panel/time-series resampling): work packages D, E and F of
`dev/plan_0.12_families_offsets_panel.md`.

### Breaking changes

- The legacy `object$fitted$y.hat.pl_exp.E.logy`, `y.hat.pl_E.inv.y`,
  `y.hat.pl_median` and `y.hat.pl_mean` fields are no longer stored.
  They duplicated `predict(type = "explog"/"harmonic"/"quantile")` but
  were not hurdle-aware (on a hurdle fit, correlation with the
  corresponding [`predict()`](https://rdrr.io/r/stats/predict.html)
  output was as low as 0.9988).
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) already
  routes through [`predict()`](https://rdrr.io/r/stats/predict.html);
  use that instead. The other `object$fitted$*` fields (`mu.nb`,
  `alpha.pl`, the `pl_*`/`prob_*`/`posterior_*` summaries) are
  unaffected (round10 0.6).

### Bug fixes

Round-9 follow-ups (`dev/review_round9.md`):

- [`lr_test()`](../reference/lr_test.md) refits now carry the full
  model’s `weights`, `family` and every
  [`offset()`](https://rdrr.io/r/stats/offset.html) term. Previously a
  weighted fit’s restricted log-likelihood came from an unweighted refit
  (silently wrong, occasionally a negative LR statistic), a Poisson or
  hurdle fit’s restricted refit errored or compared against the wrong
  nested model, and an offset model’s restricted formula silently
  dropped its offset (round10 0.1).
- [`compare_models()`](../reference/compare_models.md)’s
  NB/ZINB/Poisson/ZIP competitor baselines – including
  winsorised/razorised variants and every bootstrap refit – are now
  fitted with the same `weights` as the evzinb/evinb model, so
  [`compare_fit()`](../reference/compare_fit.md)’s AIC/BIC comparisons
  are no longer between a weighted and an unweighted likelihood (round10
  0.2).
- [`evzinb()`](../reference/evzinb.md)/[`evinb()`](../reference/evinb.md)/[`add_bootstraps()`](../reference/add_bootstraps.md)
  now validate `time` against `block` once, up front, before any
  fitting. Previously a duplicated or out-of-order `time` under
  `bootstrap_scheme = "moving_block"`/ `"stationary"` let the
  full-sample fit complete and only surfaced as every bootstrap
  replicate failing; the error now fires immediately and, when `time`
  was given without `block`, names that as the likely cause (round10
  0.4).
- Default (unweighted) fits are bit-identical again to before round9
  D.2’s weights code (verified directly against `b63b302` for
  `genevzinb2` and `hks`, both [`evzinb()`](../reference/evzinb.md) and
  [`evinb()`](../reference/evinb.md)); a residual of at most a couple of
  ULPs can remain on other inputs, down from up to 8.6e-8. See
  `has_weights` in `src/evinf.cpp` and `test-weights.R`’s round10 0.5
  tests (round10 0.5).
- `predict(type = "explog")` warns when any fitted Pareto `alpha_pl`
  used in the prediction is below 0.1: the geometric-mean prediction
  `C * exp(1 / alpha_pl)` is effectively undefined well before that (and
  before `evinf_control(alpha_pl_floor = )`, default 0.01, clamps it to
  a finite but still absurd value). No separate clamp is applied; see
  [`?predict.evzinb`](../reference/predict.evzinb.md) (round10 0.6).
- On near-Poisson data, a default (`nbinom`) fit no longer emits a
  stream of `NA/Inf replaced by maximum positive value` warnings from
  the NB dispersion line search. The search’s `eta` interval is now
  shrunk (with a small margin) so it never probes a negative `alpha_nb`,
  instead of relying on
  [`stats::optimise()`](https://rdrr.io/r/stats/optimize.html) to
  silently recover from evaluating the log-likelihood there;
  default-family fits are unaffected (round10 0.7).
- [`glance()`](https://generics.r-lib.org/reference/glance.html) reports
  `oob_fraction_mean`/`oob_fraction_min`/ `oob_fraction_max` (`NA`
  without bootstraps), a fit-level summary across usable bootstrap
  replicates of a quantity that previously lived only on each replicate;
  most informative for the block schemes, where overlapping blocks
  change how much of the data a replicate leaves out (round10 0.9).
- `time` given without `block`, with repeated values, now warns (rather
  than passing silently) for `bootstrap_scheme`s that don’t use `time`
  (`"iid"`/`"cluster"`) – `"moving_block"`/`"stationary"` already error
  on this (round10 0.4); `time` is otherwise unused for the other
  schemes, so this is the same likely-missing-`block =` mistake
  surfacing outside the case that errors (round10 0.9).
- Tightened the hurdle zero-truncation second-derivative regression test
  from a plain central finite difference (~1e-2 relative) to a
  Richardson-extrapolated one (~1e-6 relative); documented the `pscl`
  sign convention (`hurdle()`’s zero component models `P(Y > 0)`,
  evinf’s models the zero state directly) in
  [`?evinf_family`](../reference/evinf_family.md) (round10 0.9).
- CI: `R-CMD-check.yaml`’s dependency-install step now retries once on
  failure and pins an explicit cache key, to absorb the RSPM binary
  download that has intermittently failed on its first attempt (seen on
  macOS). Added `^\.claude$` to `.Rbuildignore` so a local `.claude`
  directory cannot produce an `R CMD check` NOTE or leak into a
  submitted tarball. `test-coverage.yaml` already references
  `secrets.CODECOV_TOKEN`; that repository secret still needs to be
  created in GitHub settings for Codecov to report a figure (round10
  0.8).

### New features

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) project total bootstrap runtime
  from the first `min(4, n_bootstraps)` replicates actually completing
  (round10 J.1, audit §5.11), replacing the old “full-sample fit time x
  `n_bootstraps`” proxy, which ignored parallelism entirely and could
  differ substantially from a bootstrap replicate’s own fit time. Shown
  (via [`message()`](https://rdrr.io/r/base/message.html)) when
  `verbose = TRUE` or the projection exceeds 60 seconds. The probe
  replicates duplicate (rather than change) part of the real dispatch’s
  own work, so bootstrap output for a given `boot_seed` is unaffected.

- `evinf_control(chunk_size = )` (round10 J.2, audit §5.11): the number
  of replicates/starts [`evinf_pmap()`](../reference/evinf_pmap.md)
  hands a worker at a time. `NULL` (the new default, replacing a
  hardcoded `1L`) picks
  `max(1, ceiling(B / (4 * future::nbrOfWorkers())))` at dispatch time –
  four chunks per worker. Chunk size only changes how work is grouped
  for dispatch, never each replicate’s RNG stream (verified
  empirically), so bootstrap/start output is identical across chunk
  sizes for the same seed.

- `evinf_bench_data(n, seed)` (round10 J.3, audit §5.11, decision D8): a
  synthetic-data generator with known true EVZINB parameters, for
  benchmarking and scale testing at whatever `n` is needed without
  bundling an additional `.rda` per size. `inst/bench/bench_evinf.R` now
  uses it (replacing the bundled `genevzinb2`/`hks` data it previously
  benchmarked against) and compares each timing to a stored reference
  (`inst/bench/reference_timings.rds`), flagging (in the CI log only –
  never failing the build) a case more than 2x slower than its
  reference.

- `marginaleffects` support (round10 I.1, audit §5.9) gains
  `type = "states"` (a long group/estimate frame, one group per prior
  state – `evinb` has no zero state), `"quantile"` (a single
  `quantile =` passed through `...`, defaulting to the median) and
  `"exceedance"` (a single or several `threshold =` passed through
  `...`, fanning out into groups like `"states"` when more than one is
  given). `type = "quantile"` uses the continuous
  (linearly-interpolated) mixture quantile for delta-method standard
  errors, the same fix
  [`marginal_effects()`](../reference/marginal_effects.md)’s own
  `predict_from_boot()` already applied (audit N1) – the integer
  quantile’s derivative is zero almost everywhere, which otherwise
  starves the delta method into `NA`. `marginaleffects` does not know
  evinf’s extra `...` arguments and will warn “not known to be
  supported” for `quantile =`/ `threshold =`; the prediction is still
  computed correctly.

- [`augment.evzinb()`](../reference/augment.evzinb.md) /
  [`augment.evinb()`](../reference/augment.evinb.md) (round10 I.2, audit
  §5.9): a
  [`generics::augment()`](https://generics.r-lib.org/reference/augment.html)/`broom`-style
  method appending `.fitted` (`predict(type = "harmonic")`),
  `.prob_zero`/`.prob_count`/`.prob_evi` (prior state probabilities;
  `evinb` has no zero state), `.state` (the MAP prior state), and, when
  the response is present, `.resid` (a seeded randomized quantile
  residual), `.post_zero`/`.post_count`/`.post_evi` (posterior state
  probabilities) and `.post_state` (the MAP posterior state).
  `residuals(type = )` gains a `newdata =` argument to support this
  (previously always the estimation data; unchanged when omitted).

- [`print.evzinbcomp()`](../reference/print.evzinbcomp.md) (round10 I.4,
  audit §5.9) now also shows a compact
  [`glance()`](https://generics.r-lib.org/reference/glance.html) table
  (one row per compared model: `nobs`, `npar`, `logLik`, `aic`, `bic`)
  and the [`compare_fit()`](../reference/compare_fit.md)
  paired-bootstrap comparison – previously only the compared-model names
  and bootstrap count.

- Internal [`evinf_pmf()`](../reference/evinf_pmf.md) /
  [`evinf_cdf()`](../reference/evinf_pmf.md) (round10 H.1, audit §5.8)
  are now the package’s one definition of the predictive distribution,
  family-aware across all four count x zero combinations.
  `mixture_p()`’s CDF formula and a new shared per-state-density
  building block (`evinf_state_densities()`) back both;
  `classify_states(newdata = )` and `residuals(type = "quantile")` are
  refactored onto them, and as a result now also clamp a collapsed
  `alpha_pl` against `alpha_pl_floor` (with the same warning as every
  [`predict()`](https://rdrr.io/r/stats/predict.html) type already
  gives) – they did not before. This sets up
  `predict(type = "distribution"/"quantile"/"exceedance"/"draws")`
  (below).
  `evinf_dist_params()`/[`evinf_pmf()`](../reference/evinf_pmf.md)/[`evinf_cdf()`](../reference/evinf_pmf.md)
  also gain an explicit `is_zinb =` override (default
  `inherits(object, "evzinb")`, correct for a full-sample fit): a
  bootstrap replicate does not reliably carry that class, so the default
  silently misrouted an `evzinb` replicate to the `evinb` parameter
  extraction. Every caller in this package that runs one of these on
  `object$bootstraps` now passes `is_zinb` explicitly, the same pattern
  the existing bootstrap-prediction code already used.

- `predict(type = "distribution")` (round10 H.2): the full predictive
  distribution as a long tibble (`.row`, `y`, `prob`;
  `format = "matrix"` for the raw n x K matrix). `support` defaults to
  `0:K`, `K` the ceiling of the 0.999 mixture quantile of the
  heaviest-tailed row, capped at `max_support` (default 1e5). No
  `confint` support (the distribution is already the quantity a CI would
  summarize).

- `predict(type = "quantile", quantile = <vector>)` (round10 H.3):
  several mixture quantiles at once (e.g. `quantile = c(.5, .9, .99)`),
  returned as a tibble with one `qXX` column per probability
  (`qXX_lo`/`qXX_hi` too, with `confint = TRUE`), sharing one bisection
  over all probabilities at once rather than one call per probability. A
  length-1 `quantile` is unaffected – still the original scalar return.

- `predict(type = "exceedance", threshold = <vector>)` (round10 H.4):
  exceedance probabilities `P(Y >= threshold)`, as `p_ge_<threshold>`
  columns (via `1 - F(threshold - 1)`; `threshold = 0` is exactly 1 for
  every count-valued model here, computed directly rather than at the
  undefined `F(-1)`). `confint = TRUE` supported via the same bootstrap
  machinery as the existing vector-output types.

- `predict(type = "draws", n_draws =, parameter_uncertainty =)` (round10
  H.5): predictive draws as a long tibble (`.row`, `.draw`, `y`),
  sharing the sampler
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) already uses
  ([`revzinb_fit()`](../reference/revzinb_fit.md)/[`revinb_fit()`](../reference/revinb_fit.md))
  rather than a second one. `parameter_uncertainty = TRUE` draws each
  observation’s parameters from a randomly chosen usable bootstrap
  replicate instead of the full-sample estimate. Seeded like
  [`simulate()`](https://rdrr.io/r/stats/simulate.html); leaves the
  caller’s `.Random.seed` untouched either way.

- `keep = c(...)` (round10 H.6): every H.2-H.5 type above accepts a
  character vector of `newdata` column names to carry into the result,
  for a join key on panel data instead of relying on row order.

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) gain
  `evinf_control(n_starts =, start_jitter =)` (round10 G.1, audit
  §5.10): with `n_starts > 1`, the default start plus `n_starts - 1`
  perturbed starts (coefficients jittered by `N(0, start_jitter^2)`,
  `C_EV` drawn uniformly from the candidate grid) each run the EM in
  parallel (via the same `multicore =`/`ncores =` the bootstrap dispatch
  uses), and the highest-log-likelihood replicate is kept – the EM can
  land in different local optima depending on floating-point
  accumulation order, and multiple starts are the principled response.
  Every replicate’s outcome is recorded in `object$starts` (`NULL` for
  the default `n_starts = 1`, to keep single-start objects the same size
  as before);
  [`print()`](https://rdrr.io/r/base/print.html)/[`glance()`](https://generics.r-lib.org/reference/glance.html)
  report how many starts reached the winning log-likelihood. Bootstrap
  replicates warm-start from the winning solution, same as a
  single-start fit. A new `start_seed =` argument on
  [`evzinb()`](../reference/evzinb.md)/[`evinb()`](../reference/evinb.md)
  seeds the perturbed starts and is recorded as `object$start_seed`.

- `plot(type = "trace")` (round10 G.2): the log-likelihood and `C_EV`
  traces, in two stacked panels with the warm-up/convergence boundary
  marked. With `n_starts > 1`, every perturbed start’s trace is overlaid
  in grey behind the winning start’s, in black.

- Per-bootstrap convergence detail (round10 G.3, audit §5.10): every
  bootstrap replicate now also carries `n_em_steps` (`converge`/
  `c_converged`/`c_warmup_capped` were already there).
  [`failed_bootstraps()`](../reference/failed_bootstraps.md) gains a
  `"not_converged"` category for a replicate that ran without erroring
  and isn’t degenerate, but didn’t converge – previously invisible
  there. [`glance()`](https://generics.r-lib.org/reference/glance.html)
  gains `median_boot_em_steps` and `n_boot_c_capped` (replicates whose
  `C_EV` profile hit `max.c.iter` without settling, in either phase).

- [`check_evinf()`](../reference/check_evinf.md) (round10 G.4, audit
  §5.10): a single diagnostic report (a classed tibble with a
  [`print()`](https://rdrr.io/r/base/print.html) method) gathering
  convergence, `C_EV`-on-a-boundary, the smallest fitted Pareto shape
  against `alpha_pl_floor`, failed/degenerate bootstraps, start
  agreement (`n_starts > 1`) and, for the block bootstrap schemes, the
  out-of-bag fraction – each row gets a status
  (`"ok"`/`"note"`/`"warning"`) and a one-line suggestion.

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) gain `family =`, an
  [`evinf_family()`](../reference/evinf_family.md) object (or a bare
  string, shorthand for `evinf_family(count = string)`) naming the
  count-state distribution (`count =`) and the zero process (`zero =`).

  - `count = "nbinom"` (the default, reproducing today’s model exactly)
    or `"poisson"`. A Poisson count state drops the dispersion parameter
    `Alpha.NB` entirely – not one fewer degree of freedom silently fixed
    at a boundary, but genuinely absent from `par.all`,
    [`coef()`](https://rdrr.io/r/stats/coef.html),
    [`vcov()`](https://rdrr.io/r/stats/vcov.html),
    [`confint()`](https://rdrr.io/r/stats/confint.html),
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html), and
    every bootstrap replicate’s `coef`;
    [`summary()`](https://rdrr.io/r/base/summary.html)/[`glance()`](https://generics.r-lib.org/reference/glance.html)/[`print()`](https://rdrr.io/r/base/print.html)
    show it as absent rather than `NA`. The Poisson M-step matches
    `glm(family = poisson())`’s closed-form MLE to numerical precision
    (verified directly, and via the full
    [`evzinb()`](../reference/evzinb.md)/[`evinb()`](../reference/evinb.md)
    API).
  - `zero = "mixture"` (the default) or `"hurdle"`
    ([`evzinb()`](../reference/evzinb.md) only –
    [`evinb()`](../reference/evinb.md) rejects it unconditionally,
    having no zero state to hurdle over). Under a hurdle zero process
    the zero state owns every zero outright (no mixing with the count
    state there, and the posterior for a `y = 0` row is forced to the
    zero state rather than derived from a density ratio) and the count
    state is zero-truncated for `y > 0` (its log-density gains
    `-log(1 - f0)`, `f0 = P(Y=0)` under the untruncated count
    distribution; the new score/Hessian terms this requires were derived
    symbolically and verified against central finite differences before
    being committed). With the extreme-value state pinned unreachable, a
    hurdle fit matches
    [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html)’s
    coefficients and log-likelihood to numerical precision, for both
    `count = "nbinom"` and `count = "poisson"`.
  - [`residuals()`](https://rdrr.io/r/stats/residuals.html),
    `predict(type = "quantile")`,
    [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
    [`classify_states()`](../reference/classify_states.md) all dispatch
    on the fitted family (count distribution and zero process alike);
    [`print()`](https://rdrr.io/r/base/print.html)/[`glance()`](https://generics.r-lib.org/reference/glance.html)
    report it (e.g. `"poisson/hurdle"`).
  - Default (`family = evinf_family()`) fits are numerically unchanged
    (audit §5.5, round9 E.0/E.1/E.2).

- [`compare_models()`](../reference/compare_models.md) gains
  `poisson_comparison` / `zip_comparison`, mirroring the existing
  `nb_comparison` / `zinb_comparison`: Poisson
  ([`glm()`](https://rdrr.io/r/stats/glm.html)) and zero-inflated
  Poisson (`pscl::zeroinfl(dist = "poisson")`) competitor baselines.
  Both default to `TRUE` only when the fitted model itself used
  `family = "poisson"`, `FALSE` otherwise – user-overridable either way;
  `zip_comparison` is unavailable for `evinb` objects, with the same
  defaults-to-`FALSE`-with-a-message / errors-if-`TRUE` behaviour as
  `zinb_comparison`.
  [`predict.poissonboot()`](../reference/predict.poissonboot.md) /
  [`predict.zipboot()`](../reference/predict.zipboot.md),
  [`tidy.poissonboot()`](../reference/tidy.poissonboot.md) /
  [`tidy.zipboot()`](../reference/tidy.zipboot.md) and
  [`glance.poissonboot()`](../reference/glance.zipboot.md) /
  [`glance.zipboot()`](../reference/glance.zipboot.md) are registered
  alongside the existing `nbboot` / `zinbboot` methods (neither reports
  a dispersion parameter: `alpha` is `NA` in
  [`glance()`](https://generics.r-lib.org/reference/glance.html));
  [`compare_fit()`](../reference/compare_fit.md) and
  [`oob_evaluation()`](../reference/oob_evaluation.md) need no changes,
  having already treated their model list generically (round9 E.3).

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) /
  [`add_bootstraps()`](../reference/add_bootstraps.md) gain
  `bootstrap_scheme =` for panel and time-series bootstrapping (round9
  F): `"iid"` (plain row resampling, the default when `block` is not
  given), `"cluster"` (resample whole `block` units – what `block =` has
  always done, and still the default when `block` is given),
  `"moving_block"` or `"stationary"` (block-resample each unit’s own
  time series; Kunsch 1989 / Politis and Romano 1994). The two block
  schemes need a new `time =` argument (a time index, required to be
  strictly increasing within every `block` unit’s rows as they already
  appear in the data – never sorted for you) and, optionally,
  `block_length =` (`NULL`, the default, uses `ceiling(T^(1/3))` per
  unit, messaged once at the original fit, not on every bootstrap
  replicate). `block` is optional for the two block schemes: the whole
  dataset is treated as one unit when it’s omitted. Every bootstrap
  replicate gains `$oob_fraction` next to `$boot_id` – with overlapping
  blocks the out-of-bag set is both smaller and more temporally
  correlated than under i.i.d. resampling, so out-of-bag error
  ([`oob_evaluation()`](../reference/oob_evaluation.md)) is optimistic
  relative to genuine forecasting performance under those two schemes.
  `lr_test(bootstrap = )`,
  [`compare_models()`](../reference/compare_models.md) and
  [`oob_evaluation()`](../reference/oob_evaluation.md) needed no
  changes: all three already just consume whatever `boot_id` the
  resampling generator returns. Default (`bootstrap_scheme = "iid"` /
  `"cluster"` via `block`) fits and bootstraps are numerically
  unchanged.

- [`offset()`](https://rdrr.io/r/stats/offset.html) is now supported in
  `formula_zi` and `formula_evi` (already supported in `formula_nb`),
  not just the count component. An offset there shifts the corresponding
  multinomial-logit *log-odds against the count state* –
  e.g. `formula_evi = ~ x + offset(log(population))` for a probability
  of an extreme event that scales with exposure. `formula_pareto` still
  rejects [`offset()`](https://rdrr.io/r/stats/offset.html): a shape
  parameter has no clear reading for one. There is no inheritance: a
  component that defaults to `formula_nb` gets that formula with any
  [`offset()`](https://rdrr.io/r/stats/offset.html) term stripped,
  exactly as before – an offset applies only where it is written
  explicitly. Offsets are carried through the bootstrap (indexed by
  `boot_id`, like every other design column) and through
  `predict(newdata = )` (which requires the offset variable, like the
  existing count-component offset already does). Default (no-offset)
  fits are numerically unchanged (audit §5.6, round9 D.1).

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) gain `weights =`, given as a bare
  column name, a string naming a column, or a numeric vector.
  **Frequency-weight semantics**: every observation’s contribution to
  the log-likelihood and to the EM/M-step accumulations is multiplied by
  its weight (a fit with integer weights matches a fit on the
  row-duplicated data to machine precision at the likelihood level, and
  to 1e-6-1e-8 in the fitted coefficients – floating-point accumulation
  order can shift which exact point the EM’s own convergence tolerance
  stops at, the same phenomenon as round8 A.3).
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) – and therefore `AIC`,
  `BIC` and the approximate t-based p-values – now use `sum(weights)`,
  not the row count;
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gains
  `sum_weights` alongside the unchanged, row-count `nobs`, so both are
  visible together. Weights must be positive and finite; non-integer
  (analytic) weights are allowed, though the AIC/BIC interpretation
  above assumes frequency weights. `weights =` does **not** give
  design-based standard errors for survey data – for that, resample
  primary sampling units with `block =` instead. The bootstrap resamples
  rows exactly as without weights and carries each drawn row’s weight
  along (audit §5.6, round9 D.2).

### Not implemented, by design

- `texreg` support (round10 I.5, audit §5.9, decision D5): skipped.
  [`modelsummary::modelsummary()`](https://modelsummary.com/man/modelsummary.html)
  ([`?gof_map_evinf`](../reference/gof_map_evinf.md),
  [`?tidy.evzinb`](../reference/tidy.evzinb.md)) already covers
  regression tables for `evzinb`/`evinb` models; revisit only if a user
  specifically asks for `texreg`.

## evinf 0.10.0

Implements section 4 of the internal package audit (new functionality)
and the review follow-ups in `dev/review_round1.md`.

### New features

- Bootstrap replicates that would silently skew the bootstrap summaries
  are flagged (`$degenerate` / `$degenerate_reason`): a replicate whose
  EM did not converge; one with a non-finite fitted coefficient, or one
  larger in absolute value than `evinf_control(coef_limit = )` (default
  `50`, on the linear-predictor scale); or one whose smallest fitted
  Pareto shape is non-finite or below `evinf_control(alpha_floor = )`
  (default `0.001`).
  [`failed_bootstraps()`](../reference/failed_bootstraps.md) lists them
  (new `type` column, `"error"` / `"degenerate"`);
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gains
  `n_degenerate_bootstraps` and `n_bootstraps` now counts only usable
  replicates; [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rdrr.io/r/base/summary.html) report the count.
  Every bootstrap-summary function
  ([`coef()`](https://rdrr.io/r/stats/coef.html) bootstrap extractor,
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`marginal_effects()`](../reference/marginal_effects.md)) excludes
  degenerate replicates by default and takes
  `exclude_degenerate = FALSE` to keep them.
- A bootstrap replicate whose `C_EV` estimate lands on an endpoint of
  the candidate grid is treated as degenerate (dropping those would bias
  the bootstrap distribution of `C_EV` inward); instead the count is
  stored as `object$n_c_on_boundary`, reported by
  [`glance()`](https://generics.r-lib.org/reference/glance.html) and the
  [`print()`](https://rdrr.io/r/base/print.html) boundary note, and a
  single [`warning()`](https://rdrr.io/r/base/warning.html) suggests
  widening `c.lim`.
- [`evinf_control()`](../reference/evinf_control.md) bundles the EM
  tuning settings; [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) gain a `control` argument. The
  individual tuning arguments still work but are deprecated in favour of
  `control`.
- The candidate range for C_EV is now chosen from the data by default
  (`c.lim = NULL`); it is printed with a message.
  [`c_profile()`](../reference/c_profile.md) /
  [`plot_c_profile()`](../reference/plot_c_profile.md) show the
  log-likelihood profile over that range;
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gains
  `n_above_c` and `n_em_steps`; the fitted object carries `$c_profile`,
  `$c_trace`, `$loglik_trace`.
- [`offset()`](https://rdrr.io/r/stats/offset.html) in the
  count-component formula is supported (`mu_NB = exp(x'b + offset)`),
  e.g. `y ~ x + offset(log(exposure))`.
- Standard S3 methods: [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) (bootstrap covariance),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) /
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) /
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html),
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) (response and
  randomized quantile),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`update()`](https://rdrr.io/r/stats/update.html).
  [`revzinb_fit()`](../reference/revzinb_fit.md) /
  [`revinb_fit()`](../reference/revinb_fit.md) are superseded by
  [`simulate()`](https://rdrr.io/r/stats/simulate.html).
- [`add_bootstraps()`](../reference/add_bootstraps.md) extends an
  existing fit with more replicates;
  [`failed_bootstraps()`](../reference/failed_bootstraps.md) returns the
  error messages of the replicates that failed. Bootstrap seeds are
  recorded in `$boot_seeds`.
- Progress reporting for the bootstrap loops (and for
  `lr_test(bootstrap = TRUE)` and
  [`compare_models()`](../reference/compare_models.md)) through
  `progressr` (shown when `verbose = TRUE` or a `progressr` handler is
  set), replacing the old [`cat()`](https://rdrr.io/r/base/cat.html)
  messages.
- [`classify_states()`](../reference/classify_states.md) returns the
  prior and posterior state classification per observation;
  [`state_table()`](../reference/state_table.md) cross-tabulates them.
- [`predict_grid()`](../reference/predict_grid.md) builds a one-variable
  prediction grid (other covariates held at their mean/median or modal
  level, or pinned via `at`) and evaluates the model over it in long
  form, optionally with bootstrap confidence intervals.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  fitted models: `type = "states"` (prior state probabilities over a
  covariate), `"prediction"` (harmonic-mean prediction with a bootstrap
  ribbon and quantile lines), `"coefficients"` (bootstrap coefficient
  densities), `"ppc"` (observed-vs-expected binned frequencies) and
  `"ppc_quantiles"` (observed vs. simulated tail quantiles with a 5-95%
  band).
- [`compare_fit()`](../reference/compare_fit.md) summarises the paired
  bootstrap differences (`evinf - compared`, negative favours the
  extreme-value model) in AIC, BIC and out-of-bag RMSE / RMSLE for an
  `evzinbcomp` object, with the proportion of bootstraps favouring the
  extreme-value model;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) methods
  for `evzinbcomp` and an
  [`oob_evaluation()`](../reference/oob_evaluation.md) method that
  tabulates the out-of-bag error per model.
- [`marginal_effects()`](../reference/marginal_effects.md) computes
  average marginal effects (central difference for numeric covariates,
  level-vs-reference contrasts for factors) on the harmonic mean, the
  state probabilities or a predicted quantile, with bootstrap confidence
  intervals. For `type = "quantile"`, whose bootstrap distribution is
  heavy-tailed, the reported `std.error` is a robust scale from the
  percentile interval rather than the raw standard deviation.
- `marginaleffects` compatibility: `evzinb` / `evinb` models register
  with `marginaleffects` on load, so
  [`marginaleffects::avg_slopes()`](https://rdrr.io/pkg/marginaleffects/man/slopes.html)
  and friends work with bootstrap delta-method standard errors.
- [`gof_map_evinf()`](../reference/gof_map_evinf.md) returns the
  `modelsummary` goodness-of-fit map (with an `extra` argument to append
  rows); the bundled `gm_evzinb` data object is now generated from it
  and gains an `obs_above_c_ev` row.
- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) accept `block` as a bare column
  name (`block = id`) as well as a string.
- `print(summary(model))` reports the number of observations at or above
  C_EV and notes when the log-likelihood was recomputed.

### Bug fixes

- `predict(type = "quantile")` and `marginal_effects(type = "quantile")`
  parametrised the negative-binomial part of the mixture by `Alpha.NB`
  where every other part of the package (the likelihood,
  `residuals(type = "quantile")`,
  [`simulate()`](https://rdrr.io/r/stats/simulate.html)) uses
  `size = 1 / Alpha.NB`. Predicted quantiles now use the correct
  dispersion; the effect is small for `evzinb` (`Alpha.NB` near 1) and
  can be large for an over-dispersed `evinb` fit.

- `marginal_effects(type = "quantile")` no longer returns zeros. The
  mixture quantile is rounded to an integer for
  [`predict()`](https://rdrr.io/r/stats/predict.html), but a central
  finite difference of that step function is zero almost everywhere; the
  marginal- effects path now differentiates the continuous (unrounded)
  quantile. `quantiles_from_*()` gain a `round` argument (`TRUE` by
  default; `predict(type = "quantile")` is unchanged).

- `marginal_effects(method = "difference")` is now implemented for
  numeric covariates (average change from a `delta`-unit increase,
  default 1 unit); it was previously accepted and ignored.
  `type = "quantile"` defaults to `method = "difference"`.

- `marginal_effects(type = "quantile")` caps the rows it averages over
  at `n_max` (new argument, default 500; automatic above
  `nrow * n_bootstraps = 2e5`, or whenever set explicitly; `n_max = Inf`
  disables it), with a message. The per-observation mixture-quantile
  solve made this prohibitively slow on data the size of `hks`.

- [`update()`](https://rdrr.io/r/stats/update.html) no longer embeds the
  whole data frame in the refitted model’s stored call.
  [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) keep `data` as the expression the
  user passed; [`update()`](https://rdrr.io/r/stats/update.html)
  re-evaluates it, falling back to the embedded copy (bound to a symbol)
  only when the expression can no longer be resolved. `model$call` and
  `str(model)` stay small on large data.

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) resolve a bare `block` name to the
  matching column of `data` before trying to evaluate it, so an
  unrelated object of the same name in the calling environment no longer
  shadows the column.

- [`add_bootstraps()`](../reference/add_bootstraps.md) errors if
  `boot_seed` was already used for this model (the `%dorng%` stream is
  fully determined by the seed, so it would silently duplicate existing
  draws and shrink the bootstrap SEs).
  [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) now always record the seed actually
  used (drawing one when `boot_seed = NULL`), so `object$boot_seeds` is
  complete.

- `mixture_p()` (the mixture CDF behind `residuals(type = "quantile")`)
  now uses the discretised Pareto CDF that matches the pmf the
  likelihood uses (`1 - (C/(y+1))^a` for `y >= C`), rather than the
  continuous `1 - (C/y)^a`. Randomized quantile residuals shift by a
  small amount in the extreme-value tail (on `genevzinb2`, 12 of 100
  residuals move, max change 0.015).

- [`evinb()`](../reference/evinb.md) no longer runs the EVZINB EM step
  (which updates the zero-inflation block) during the warm-up phase – a
  copy-paste artefact from the pre-0.10.0 code. The zero-inflation
  intercept is now held fixed throughout, as the model intends.
  Estimates are unchanged to machine precision on the tested data (the
  fixed intercept starts far enough from zero that the spurious update
  was numerically inert).

- Block-bootstrap: the block variable is now included in the single
  [`na.omit()`](https://rdrr.io/r/stats/na.fail.html) step, so a model
  whose block column has missing values where the model variables do not
  no longer mis-indexes the resamples (previously could error or
  silently sample the wrong rows).

- [`lr_test()`](../reference/lr_test.md) refits the restricted models
  with the full model’s control settings (candidate range for C,
  tolerances, `pdf.pl.type`, …) and warm- started from the full-model
  estimates. Previously it used the package defaults, so a model fitted
  with a non-default `c.lim` was compared against a restricted fit that
  searched a different candidate set for C_EV (the LR statistic could
  even come out negative).

- The internal check that the reported log-likelihood equals the
  log-likelihood at the returned parameters no longer warns from inside
  every bootstrap; it recomputes silently, records
  `object$loglik_recomputed`, and (only for the full-sample fit, only
  when `verbose = TRUE`) emits a single message.

- A user-registered parallel backend (`doParallel`, `doFuture`, …) is
  left untouched when a function is called with `multicore = FALSE`.

- A non-finite value produced by an in-formula transformation
  (e.g. `log(x)` with `x <= 0`) now raises an informative error naming
  the column instead of misbehaving in the C++ code.

- User-supplied `init.Beta.NB` is used (regression-test hardened).

- `evinb` parameter count and `predict.*boot(pred = "original")`
  indexing fixes (carried over from the 0.9.4 audit follow-ups).

- [`predict()`](https://rdrr.io/r/stats/predict.html) on the `zinb` slot
  of a [`compare_models()`](../reference/compare_models.md) result with
  `type = "counts"` (or `type = "all"`, or
  `type = "counts", confint = TRUE`) no longer errors with “\$ operator
  is invalid for atomic vectors”.

- `lr_test(bootstrap = TRUE)` no longer errors (“Tibble columns must
  have compatible sizes”) when any bootstrap replicate failed or was
  flagged degenerate. It now filters to the usable replicates first,
  like every other bootstrap summary, and gains
  `exclude_degenerate = TRUE` (audit0.10 §1.1); the results also report
  `n_bootstraps_used` next to `n_failed_bootstraps`.

- `summary(standard_error = FALSE)` / `tidy(standard_error = FALSE)` no
  longer error (“Column ‘se’/‘std.error’ not found”) when the model has
  bootstraps: `approx_t_value` is now silently forced to `FALSE` along
  with it, and `print.summary.*()` renders correctly with the
  `se`/`approx_t` columns missing (audit0.10 §1.2).

- `compare_models(razorize = TRUE)` refits NB/ZINB bootstraps on the
  wrong rows whenever the razorised data had fewer rows than the full
  data (which it always does): the bootstrap resample indices were used
  as-is against the smaller `data_razor`, mixing in unrelated or
  out-of-range rows. Resamples are now mapped onto `data_razor`’s own
  rows before refitting. Winsorised out-of-bag error is now computed
  against the raw (unwinsorised) outcome, not the winsorised one, so it
  is comparable to the EVZINB/EVINB OOB error.
  `inner_nb()`/`inner_zinb()`/`boot_refit_one()`/[`oob_evaluation()`](../reference/oob_evaluation.md)’s
  internal [`try()`](https://rdrr.io/r/base/try.html)s no longer print
  to the console on a failed replicate (audit0.10 §1.5).

- `marginal_effects(variables = )` errors on an unrecognised covariate
  name (listing the available ones) instead of silently returning a
  0-row tibble. A numeric covariate that only enters the model’s
  formulas wrapped in
  [`factor()`](https://rdrr.io/r/base/factor.html)/[`as.factor()`](https://rdrr.io/r/base/factor.html)/[`cut()`](https://rdrr.io/r/base/cut.html)
  (e.g. `y ~ factor(g_num)`) is now treated as categorical
  (level-vs-reference contrasts), instead of being perturbed as a number
  and producing unseen factor levels; one wrapped only in
  [`poly()`](https://rdrr.io/r/stats/poly.html)/`ns()`/`bs()` keeps the
  numeric derivative/difference path with its perturbation clamped to
  the covariate’s observed range. A covariate used both ways across
  formula components errors clearly (audit0.10 §1.10).

- A singular M-step Hessian no longer aborts the fit (or, on some BLAS
  backends, silently returns a wildly ill-conditioned step): the Newton
  step now uses `arma::solve(..., solve_opts::no_approx)`, which reports
  failure instead of throwing or returning garbage; on failure it
  retries once with a small ridge, and if that also fails the affected
  block keeps its pre-step value for that EM step (audit0.10 §1.3). This
  is also the usual reason a bootstrap replicate failed.

- The EM outer loop (the C_EV profile update) could in principle run
  forever if the profile oscillated between two candidate values.
  [`evinf_control()`](../reference/evinf_control.md) gains `max.c.iter`
  (default 50), capping each phase separately; hitting the cap in the
  convergence phase sets `converge = FALSE` (see the new `$c_converged`
  / [`glance()`](https://generics.r-lib.org/reference/glance.html)
  column to tell this apart from the inner EM not converging) and, for a
  full-sample fit, a [`warning()`](https://rdrr.io/r/base/warning.html)
  names the last two C_EV values visited.
  [`em_profile_c()`](../reference/em_profile_c.md) also now uses
  [`which.max()`](https://rdrr.io/r/base/which.min.html), so an exact
  tie in the profile no longer returns a length \> 1 `c_hat` and every
  candidate being `NaN`/infinite errors clearly instead of silently
  breaking the outer loop (audit0.10 §1.4).

- The likelihood could underflow to `-Inf` for a large count or a small
  Pareto shape: the discretised Pareto log-pmf now uses a
  cancellation-free form (`a*log(C/y) + log(-expm1(a*log(y/(y+1))))` in
  place of `log((C/y)^a - (C/(y+1))^a)`), the NB/Pareto mixture is
  combined with a log-sum-exp instead of summing on the natural scale,
  the NB log-pmf uses [`lgamma()`](https://rdrr.io/r/base/Special.html)
  instead of an O(y) loop, and the multinomial state probabilities (in
  the C++ M-step and in `prob_from_evzinb()` / `prob_from_evinb()`) use
  a numerically stable softmax. Coefficients move by at most ~2e-10 and
  log-likelihood by at most ~7e-12 on the identity fixtures – well under
  the 1e-6 the round’s numerical-identity gate would have required
  flagging (audit0.10 §1.11).

- [`evzinb()`](../reference/evzinb.md) /
  [`evinb()`](../reference/evinb.md) now validate the response after
  [`na.omit()`](https://rdrr.io/r/stats/na.fail.html): a negative,
  non-finite or non-integer value errors, naming the count and the
  problem, instead of being silently misread (a non-integer count is
  effectively ceiling()’d by the NB part of the C++ code but used
  exactly by the Pareto part; a negative one produced a cryptic
  “argument is of length zero” several layers down).
  `evinf_control(prune.c.range = )` now requires `[0, 1)` (was `[0, 1]`;
  `1` passed validation but crashed with “invalid ‘size’ argument”);
  [`em_c_candidates()`](../reference/em_c_candidates.md) clamps its
  internal sample size to `>= 0`, skips pruning entirely below 3
  candidates, and no longer risks
  [`sample()`](https://rdrr.io/r/base/sample.html)’s length-1-population
  trap (`sample(2, ...)` samples from `1:2`, not the single candidate
  `2`) on a 3-value grid. Pruning’s random draw is now reproducible
  without touching the caller’s `.Random.seed`, via a generalised
  `evinf_seeded_sample()` (audit0.10 §1.9).

- [`lr_test()`](../reference/lr_test.md) no longer emits
  [`evzinb()`](../reference/evzinb.md)/[`evinb()`](../reference/evinb.md)’s
  deprecation warning on every restricted refit (once per model, or once
  per model x bootstrap with `bootstrap = TRUE`). The restricted refits
  now pass a modified copy of the full model’s `control` object (its
  `init.*` fields set from the full-model estimate) instead of ~20
  individual tuning arguments, which also means a setting added to
  [`evinf_control()`](../reference/evinf_control.md) after the model was
  fitted (e.g. `max.c.iter`) is carried over automatically instead of
  needing to be added to a hand-picked argument list (audit0.10 §1.7).

- `evinf_control(pdf.pl.type = "exact")` was accepted and stored but had
  no effect: the M-step always used the continuous-Pareto
  gradient/Hessian for the Pareto block, giving bit-identical estimates
  to `"approx"`. `"exact"` now uses the analytic gradient/Hessian of the
  *discretised* Pareto log-pmf (the pmf the likelihood itself always
  uses) in the Newton step, computed in the same cancellation-free form
  as the likelihood (audit0.10 §1.11). The default stays `"approx"`, and
  default estimates are unchanged. See
  [`?evinf_control`](../reference/evinf_control.md) for what each option
  does (audit0.10 §1.8).

- A bootstrapped p-value of exactly `0` (no draw crossed the estimate)
  is now floored at `1 / B`, where `B` is the number of usable bootstrap
  replicates – the true p-value could be anywhere in `[0, 1/B)`, so
  reporting exactly `0` overstates the precision `B` draws can deliver.
  [`print.summary.evzinb()`](../reference/print.summary.evzinb.md) /
  [`print.summary.evinb()`](../reference/print.summary.evzinb.md) show
  this as `"< 1/B"` (e.g. `"<0.01"` for 100 usable bootstraps) instead
  of the default, misleadingly precise `"<2e-16"` (audit0.10 §1.11).

- `update(model, data = new_data)` kept the *old* data’s data-driven
  `control$c.lim` / `control$init.C` (both were written into
  `object$control` at the original fit), silently reusing a candidate
  range for chosen for data the model no longer uses. If the original
  range was itself data-driven (not pinned by the user via
  `evinf_control(c.lim = )`) and `data` is among the arguments being
  changed, they are now reset to `NULL` and re-resolved from the new
  data, with the usual message.
  [`?update.evzinb`](../reference/update.evzinb.md) also documents that
  changing `formula_nb.` does not propagate to a component formula that
  was originally left `NULL` and inherited from it – that component
  keeps its own formula regardless (audit0.10 §1.11).

- `object$props` / `object$resp` (and the `fitted$prob_*` /
  `posterior_*` vectors derived from them) came from the E-step at the
  *start* of the last EM step, one step behind the returned
  coefficients. They are now recomputed at the actual returned
  parameters and final C_EV before [`evzinb()`](../reference/evzinb.md)
  / [`evinb()`](../reference/evinb.md) return, using the same stable
  softmax as the C++ E-step. Point predictions
  (`predict(type = "harmonic")` etc.) are unaffected – only these
  diagnostic quantities change, by up to ~0.008 on the bundled example
  data (audit0.10 §1.11).

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a fitted
  model errored on ggplot2 \< 3.5.0 (`scale_*_continuous()` didn’t gain
  the `transform =` argument until 3.5.0). The four log1p-scale call
  sites in [`plot.evzinb()`](../reference/plot.evzinb.md) /
  [`plot.evinb()`](../reference/plot.evzinb.md) now pick `transform =`
  or the older `trans =` based on the installed ggplot2 version, and the
  `(>= 3.5.0)` floor on `ggplot2` in `Suggests` is removed (round8 0.1).

- `pdf.pl.type = "exact"`’s gradient/Hessian went to `NaN` for a sharply
  peaked Pareto block (large `alpha * |log(C/y)|`, e.g. `C = 100`,
  `y = 1e4`, `alpha ~ 403`) because `pareto_exact_derivs_fun()` formed
  `(C/y)^alpha` and `(C/(y+1))^alpha` separately in its numerator even
  though the denominator already used a cancellation-free form; both
  underflow to exactly 0 there, giving `0/0`. The `NaN` failed safe –
  the M-step just stopped updating the Pareto block silently – but is
  now fixed by factoring the same term out of the numerator (review §3,
  round8 0.2).

- `object$fitted$y.hat.pl_*` (the state-probability-weighted point
  predictions) were computed from the E-step’s one-step-stale prior
  state probabilities, while `object$props` / `object$resp` (and the
  `fitted$prob_*` / `posterior_*` vectors derived from them) already
  used the final, recomputed ones – so `fitted$y.hat.pl_E.inv.y` and
  `predict(type = "harmonic")` disagreed by a small but nonzero amount
  (`cor() = 0.9999999`, not 1). Both are now computed from the same
  final props (review §4, round8 0.3).

- [`oob_evaluation()`](../reference/oob_evaluation.md) on an
  `evzinbcomp` object masked a degenerate evinf bootstrap replicate’s
  out-of-bag error to `NA` in the `evinf` column only, leaving the
  compared `nb` / `zinb` columns unmasked at that row – so a column-wise
  `na.rm = TRUE` summary (as the vignette’s model-evaluation section
  does) compared medians computed over different replicate sets. Every
  column is now masked at the union of `NA` positions, and the row mask
  is exposed as `attr(out, "excluded")` (review §5, round8 0.4).

- [`compare_fit()`](../reference/compare_fit.md)’s `aic` / `bic` rows
  for a `*_razor` or `*_winsor` slot are not comparable to the evinf
  model’s – a razorised fit is estimated on fewer observations, and a
  winsorised fit on a different outcome – even though the `rmse` /
  `rmsle` rows now are (OOB error is always against the raw outcome).
  Those two metrics now come back `NA` for those slots, with a one-line
  footnote from [`print()`](https://rdrr.io/r/base/print.html) when any
  are present (review §6, round8 0.5).

- The warm-up phase’s C_EV profile could hit `max.c.iter` without
  settling, same as the convergence phase, but nothing recorded it –
  `$c_converged` and its
  [`warning()`](https://rdrr.io/r/base/warning.html) only ever covered
  the convergence-phase loop. Recorded now as `$c_warmup_capped`, with
  its own [`warning()`](https://rdrr.io/r/base/warning.html) for a
  full-sample fit; it does not affect `$converge` (review §7, round8
  0.6).

- `inner_nb()` / `inner_zinb()` (the per-bootstrap refits behind
  [`compare_models()`](../reference/compare_models.md)) computed
  out-of-bag error against `data[-boot_id, ]`, which silently returns
  zero rows rather than all of them when `boot_id` is empty – a resample
  where razorising leaves no drawn row behind. Both now guard explicitly
  and fail the same way a caught
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) /
  [`pscl::zeroinfl()`](https://rdrr.io/pkg/pscl/man/zeroinfl.html) error
  already does, so every existing `inherits(b, "try-error")` check picks
  it up (review §7, round8 0.7).

- CI: added an `ubuntu-latest` / `oldrel-1` job to `R-CMD-check.yaml` –
  the job that would have caught round8 0.1’s ggplot2-version failure
  (round7 prompt E.4, review §2, round8 0.8).

- The count-likelihood closed form
  `lgamma(y + 1/alpha) - lgamma(1/alpha) - lgamma(y + 1)` (round 7)
  partially cancels for a large `y` with a small `1/alpha` – checked
  against a Kahan-summed reference loop (plain summation of the
  pre-round-7 loop is not itself a trustworthy reference at this scale)
  at up to ~1.5e-10 relative error for `y` up to 1e6 and `alpha` down to
  `1e-3`. Switched to the algebraically identical, cancellation-free
  `-log(y + 1/alpha) - lbeta(y + 1, 1/alpha)`, which was at least as
  accurate in every case checked (review §7, round8 0.9). The
  Kahan-summed reference used to check this also showed that the
  *pre-round-7* loop (plain summation) itself drifts by ~1e-8 at large
  counts – so a fit of large counts from before 0.10.0 had a slightly
  wrong log-likelihood all along, not merely a slower one (round9 0.6).

- A fitted Pareto shape (`alpha_pl`) that collapses toward 0 made
  `predict(type = "explog")` return `Inf` and
  `predict(type = "harmonic")` return an astronomically large finite
  number (e.g. ~1e22 x `C` on `hks` with an ordinary specification)
  instead of erroring or warning – both involve `exp(1 / alpha_pl)` or
  `1 / alpha_pl`. A shared helper (`evinf_clamp_alpha_pl()`) now floors
  `alpha_pl` at `evinf_control(alpha_pl_floor = )` (default `0.01`) in
  `harmonic_calc()`, `explog_calc()`, the derived Pareto-tail summaries
  in `$fitted`
  ([`em_fitted_values()`](../reference/em_fitted_values.md)), and the
  quantile-prediction clamp that already existed for
  `quantiles_from_evzinb()` (extended to `quantiles_from_evinb()`, which
  previously lacked it). The helper warns once per call, naming how many
  observations were clamped – except inside
  [`em_fitted_values()`](../reference/em_fitted_values.md), which runs
  on every EM fit including every bootstrap replicate, so it clamps
  silently there rather than warning on routine fits.
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gains
  `min_alpha_pl` (the true, unclamped value) and
  [`print()`](https://rdrr.io/r/base/print.html) adds a note when it
  falls below the floor, so a collapsed extreme-value shape stays
  visible without digging (review §2, round9 0.1). The opposite
  direction – `alpha_pl` overflowing
  [`exp()`](https://rdrr.io/r/base/Log.html) to literal `Inf` (an
  extreme `Beta.PL` coefficient on a sparse factor level, rather than a
  collapsing tail) – isn’t a case a floor helps with:
  `harmonic_calc()`’s `(1 + alpha_pl) / alpha_pl` computed
  `Inf/Inf = NaN` there. Rewritten as `1/alpha_pl + 1`, exact for any
  finite `alpha_pl` and correct at `alpha_pl = Inf` too (the
  extreme-value contribution’s mathematical limit there is `C`), so no
  ceiling is needed either.

- The round8 A.2 closed form for the NB dispersion Hessian’s alpha-alpha
  entry switched to its O(y) loop fallback only for `y <= 30`, but the
  cancellation it guards against is governed by the product
  `alpha_nb * y`, not `y` alone – the near-Poisson regime (small
  `alpha_nb`) is exactly where this mattered and exactly where the
  round8 grid (`alpha >= 1e-3`) never checked. A fresh grid down to
  `alpha = 1e-6` found the closed form 18% off a loop reference at
  `y = 31, alpha = 1e-6` (`alpha_nb * y = 3.1e-5`), 0.47% off at
  `y = 50`, and still 0.27% off at `y = 100` – errors a `y > 30` guard
  let straight through. The guard now switches on `alpha_nb * y > 0.1`,
  which keeps a comfortable margin above where the closed form’s
  relative error crosses `1e-9` (observed worst case ~1e-11 once
  `alpha_nb * y` clears that cutoff); a large `y` together with a
  vanishingly small `alpha_nb` still takes the O(y) loop rather than the
  (still available, but not implemented here) small-product series
  expansion – accepted per the round9 brief, since the loop is only
  slow, not wrong. This matters directly for the round9 0.11.0 Poisson
  count family (`alpha_nb -> 0` is its limit) (review §4, round9 0.4).

- `glance()$n_bootstraps` no longer counts every bootstrap replicate —
  it counts the **usable** ones (neither errored nor degenerate). The
  three columns `n_bootstraps`, `n_failed_bootstraps` and
  `n_degenerate_bootstraps` now partition the number of replicates
  requested. The [`gof_map_evinf()`](../reference/gof_map_evinf.md) row
  labels were retitled accordingly (“Usable bootstraps”, “Failed
  bootstraps”, “Degenerate bootstraps”) and given title case throughout;
  the `raw` names (i.e. the
  [`glance()`](https://generics.r-lib.org/reference/glance.html) column
  names) are unchanged.

- The parallel backend is now **`future` / `furrr`** instead of
  `foreach` / `doParallel` / `doRNG` (which are no longer imported). Set
  a plan once for your session —
  `future::plan(future::multisession, workers = 8)` — and every
  bootstrap loop ([`evzinb()`](../reference/evzinb.md),
  [`evinb()`](../reference/evinb.md),
  [`add_bootstraps()`](../reference/add_bootstraps.md),
  `lr_test(bootstrap = TRUE)`,
  [`compare_models()`](../reference/compare_models.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`marginal_effects()`](../reference/marginal_effects.md)) uses it. The
  `multicore` argument now defaults to `NULL` (respect the current
  plan); `multicore = TRUE` still works as a shortcut that sets a
  temporary `multisession` plan for the one call and restores the
  previous plan on exit, and `multicore = FALSE` still forces sequential
  execution. See the new “Parallel processing” section in
  [`?evzinb`](../reference/evzinb.md).

- Because the RNG is now derived with `furrr`’s per-element L’Ecuyer
  streams, the bootstrap resamples drawn for a given `boot_seed` differ
  from earlier versions (the resampling distribution is unchanged, and
  results no longer depend on the number of workers). Pin results you
  need to reproduce.

- `future` and `furrr` are new hard dependencies; `foreach`,
  `doParallel`, `doRNG` and **`mistr`** are dropped.

- The likelihood, CDF, quantile prediction, residuals,
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) and the
  posterior state probabilities now all share a single **discretised
  Pareto** (`R/dist_pareto.R`): pmf for integer . The
  `'harmonic'`/`'explog'` point predictions still use the
  continuous-Pareto harmonic/geometric-mean formulas as a closed-form
  approximation (documented in
  [`?predict.evzinb`](../reference/predict.evzinb.md)), so they are the
  one place that is not computed from the discretised distribution.
  Previously `predict(type = "quantile")` / `quantiles_from_*()` /
  `marginal_effects(type = "quantile")` built the mixture with `mistr`
  and inverted it there. The new path bisects the same mixture CDF used
  by `residuals(type = "quantile")` and the likelihood, so it also
  **corrects the negative-binomial dispersion** those quantiles used
  (they parametrised the NB by `Alpha.NB` rather than the canonical
  `size = 1 / Alpha.NB`). For an `evzinb` fit, where `Alpha.NB` is near
  1, predicted quantiles move by at most a count or two; for an `evinb`
  fit with a strongly over-dispersed count component the old quantiles
  could be off by a large factor.
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) /
  [`revzinb_fit()`](../reference/revzinb_fit.md) /
  [`revinb_fit()`](../reference/revinb_fit.md) draw the extreme-value
  part with `floor(C * U^(-1/alpha))` (was `round(...)`), so simulated
  extreme-value counts are ~0.5 lower on average and never below `C`.

- The minimum R version is now 4.1.0. The `NAMESPACE` uses delayed S3
  method registration for `insight` / `marginaleffects`, which needs R
  \>= 3.6.0; 4.1 is the common floor for packages using that pattern.

- The approximate bootstrap runtime estimate is printed only when
  `verbose = TRUE` (it was always printed before 0.9.4; this note was
  missing from the 0.9.4 changelog).

- `predict(type = "all")` and every `confint = TRUE` output now lead
  with the canonical state-probability columns (`pr_zero`, `pr_count`,
  `pr_evi`), keeping the deprecated `pr_zc` / `pr_pareto` as trailing
  duplicates — matching what `predict(type = "states")` already did.

- Default fits change slightly: with `c.lim = NULL` the candidate set
  for C_EV is data-driven and `init.C` defaults to the median of that
  set, so estimates from a default 0.9.x call are not bit-identical to a
  default 0.10.0 call. Pin `evinf_control(c.lim = ..., init.C = ...)` to
  reproduce an older fit.

- `gm_evzinb` gains a row (`obs_above_c_ev`) and its `parameter` row is
  now formatted with 0 decimals; regenerate any cached copy with
  [`gof_map_evinf()`](../reference/gof_map_evinf.md).

- The `hks` column `brv_AllLag` is renamed `brv_AllLag_log` (it is on
  the log scale, like the other `_log` columns). There is no alias —
  code referring to the old name will get an immediate “object not
  found” / “column not found” error.

- [`predict()`](https://rdrr.io/r/stats/predict.html) on the `nb` /
  `zinb` slot of a [`compare_models()`](../reference/compare_models.md)
  result no longer accepts `type = "evinf"` (a plain NB / ZINB has no
  extreme-value state);
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) now rejects it.

- The three internal `marginal.effect.*` helpers (never exported,
  superseded by
  [`marginal_effects()`](../reference/marginal_effects.md)) were
  removed.

- **[`compare_fit()`](../reference/compare_fit.md) sign convention.**
  The paired bootstrap difference is now `evinf - compared` (was
  `compared - evinf`); `prop_evinf_better` is now `mean(diffs < 0)`. The
  print header and the
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) x-axis label
  already said “negative favours evinf” — it was the computation that
  disagreed with them (a probe on `genevzinb2` showed a *positive*
  median with `prop_evinf_better = 1` for a model that clearly wins on
  AIC). [`compare_fit()`](../reference/compare_fit.md) /
  [`plot.evzinbcomp()`](../reference/compare_fit.md) also gain
  `exclude_degenerate = TRUE`, and
  [`oob_evaluation()`](../reference/oob_evaluation.md) now honours it
  for a single evinf model.

- The default `conf_level` for
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`marginal_effects()`](../reference/marginal_effects.md) is now `0.95`
  (was `0.9`), matching
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html). Pass
  `conf_level = 0.9` explicitly to keep the old default.

- **Deprecations planned for removal in 0.11.0:** the pre-0.9.4
  `component = "nb"/"zi"/"evinf"` aliases (use
  `"count"`/`"zero"`/`"evi"`); passing the individual EM tuning
  arguments (`max.diff.par`, `c.lim`, `init.C`, …) directly to
  [`evzinb()`](../reference/evzinb.md)/[`evinb()`](../reference/evinb.md)
  instead of through `control = evinf_control(...)`; and the deprecated
  `pr_zc`/`pr_pareto` column names and
  `fitted$prob_pareto`/`fitted$posterior_pareto` duplicate fields (use
  the canonical `pr_zero`/`pr_evi` and `prob_evi`/`posterior_evi`). All
  of these still work in 0.10.0 and most already warn when used.
  [`revzinb_fit()`](../reference/revzinb_fit.md)/[`revinb_fit()`](../reference/revinb_fit.md)
  are superseded by
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) but are not
  deprecated and have no planned removal.

### Documentation

- [`?vcov.evzinb`](../reference/vcov.evzinb.md),
  [`?confint.evzinb`](../reference/confint.evzinb.md) and the new
  `?marginaleffects-methods` page note that `c_ev` is estimated on a
  discrete grid, so continuous delta-method standard errors that perturb
  it should be read with care;
  [`marginal_effects()`](../reference/marginal_effects.md) (bootstrap)
  is the recommended route for effect uncertainty.
  [`?confint.evzinb`](../reference/confint.evzinb.md) gains an example
  using `c_ev` / `alpha_nb`.
- New `pkgdown` reference index grouping the exported functions
  (Fitting, Summaries & tables, Prediction & effects, Diagnostics &
  plots, Model comparison, Simulation, Data).
- [`?hks`](../reference/hks.md) now documents the columns as they
  actually ship (the previous help page listed several columns that are
  not in the data and omitted the `_log` transforms) and explains that
  `log1p(troopLag)` etc. can be used directly in the formula since
  0.9.4.
- GitHub Actions workflows for `R CMD check`, test coverage and the
  pkgdown site; coverage and check badges in the README.
- The per-observation fitted-value loop in the estimation routines is
  vectorised (no change to results).
- Internal: the twelve near-identical bootstrap-refit loops in
  [`compare_models()`](../reference/compare_models.md) are replaced by a
  single `boot_refit_family()` helper (output unchanged).
- Internal: the 1,800-line `R/a019.R` is split into six documented,
  de-duplicated files (`R/em_candidates.R`, `R/em_profile_c.R`,
  `R/em_step.R`, `R/em_fixed_c.R`, `R/em_fitted.R`, `R/em_fit.R`), one
  EM/ECME driver [`em_fit()`](../reference/em_fit.md) for both models
  instead of the two ~90%-duplicated `*.regression.fun()` pairs.
  Estimates are unchanged (a numerical-identity test suite pins the
  pre-split output). The three unused `prediction.*.fun()` legacy
  helpers were removed.
- `evinf_control(prune.c.range = ...)` now also thins the candidate set
  for [`evinb()`](../reference/evinb.md) (it was silently ignored there
  before), and the “more than 100 candidates” warning now fires for
  [`evinb()`](../reference/evinb.md) too.
- [`?hks`](../reference/hks.md): the `_log` columns are documented as a
  rule ([`log1p()`](https://rdrr.io/r/base/Log.html) for the personnel
  counts, [`log()`](https://rdrr.io/r/base/Log.html) for the episode
  duration), and the help notes that the bundled data carry no conflict
  identifier.
- [`?marginal_effects`](../reference/marginal_effects.md) /
  [`?tidy.evzinb`](../reference/tidy.evzinb.md) /
  [`?gof_map_evinf`](../reference/gof_map_evinf.md) gain guidance on
  harmonic-mean effect intervals and on the `modelsummary` `shape`
  argument.
- Internal (audit §5.4, round8 A.1):
  [`em_profile_c()`](../reference/em_profile_c.md) used to call
  `log_lik_fun()` once per `C_EV` candidate, redoing the
  state-probability and count-log-likelihood computation (which doesn’t
  depend on `C`) every time. New C++ `log_lik_profile_fun()` computes
  that shared work once and profiles the whole candidate grid in one
  call; [`em_profile_c()`](../reference/em_profile_c.md)’s return shape,
  [`which.max()`](https://rdrr.io/r/base/which.min.html) behaviour and
  all-infinite error are unchanged. Verified to `1e-10` against the old
  per-candidate calls, and the selected `c_hat` is unchanged (not just
  close) on every identity fixture.
- Internal (audit §5.4, round8 A.2): the two remaining O(y) loops in
  `delldtheta_nb_i_fun()` / `d2elldtheta2_nb_i_fun()` (the NB dispersion
  score and Hessian) are closed forms via
  [`digamma()`](https://rdrr.io/r/base/Special.html)/[`trigamma()`](https://rdrr.io/r/base/Special.html).
  The Hessian’s closed form cancels catastrophically for a small
  `alpha * y` (not just a small `y`), so it’s used only above a cutoff
  on that product, with the loop (already trivially cheap in that
  regime) kept below it – see round9 0.4 below, which corrected the
  cutoff variable this bullet originally (and wrongly) described as
  `y > 30`. Verified to `1e-9` against the old loops over `y` in
  `{0, 1, 5, 100, 1e4, 1e5}` x `alpha` in `{1e-3, 0.01, 0.5, 1, 5, 50}`;
  the M-step gradient/Hessian are unchanged on the identity fixtures.
- Internal (audit §5.4, round8 A.3): `log_lik_fun()` and
  `update_bfgs_fun()`’s per-observation loops rebuilt a linear predictor
  (`trans(X.submat(i, ...))`) and, for the four M-step BFGS blocks,
  allocated a fresh gradient/Hessian block via a per-row function call –
  on every row, every BFGS sub-iteration, and `log_lik_fun()` alone is
  called dozens of times per [`em_step()`](../reference/em_step.md)
  (once per evaluation of each of the four
  [`stats::optimise()`](https://rdrr.io/r/stats/optimize.html) line
  searches in `R/em_step.R`). Replaced with precomputed linear
  predictors (one matrix-vector product per block) and gradient/Hessian
  accumulation as `X' w` / `X' diag(w) X`. A full `hks` fit went from
  1.1x faster (A.1 + A.2 alone) to a platform-dependent 1.9x-8.4x faster
  (round9 0.5, review §3: the original single 8.4x/163x headline was
  measured on Apple Accelerate and did not reproduce on Linux/OpenBLAS,
  where the same `hks` fit was only 1.9x faster – quote a range, not one
  number, and see `inst/bench/bench_evinf.R`, now tracked and
  CI-runnable, for how to reproduce either end of it); see `A.4`’s
  benchmark table for the Apple Accelerate figures. Verified against the
  pre-A.3 code on 5 cases (`genevzinb2` and `hks`, both Pareto types,
  plus an `evinb` fit) at machine precision (max abs diff ~2e-12); the
  identity fixtures are unchanged at `1e-8`, with `c_hat` exactly (not
  just closely) unchanged on those cases. That comparison is on a single
  call at identical fixed inputs, not on a full fit’s trajectory: the
  reordering perturbs each Newton step at the ~1e-12 level, and on data
  with a close second optimum that is enough for the *iterated* EM to
  converge somewhere else. On one factor-covariate fit this moved the
  log-likelihood from -253.5553 to -253.6816 and `min(alpha_pl)` from
  1.91 to 0.973 on some platforms (review §1) – “estimates unchanged”
  above is therefore too strong as a blanket claim; read it as
  “unchanged on every case checked so far”, with a dedicated
  fixed-trajectory regression test now guarding that specific case
  (round9 0.3) and the `alpha_pl -> 0` consequence guarded separately
  (round9 0.1).

## evinf 0.9.4

This release works through sections 1-3 of the internal package audit:
it fixes substantive statistical issues, a number of usability bugs, and
brings the documentation and metadata up to date. A `testthat` suite has
been added.

### Breaking changes / deprecations

- **Likelihood-ratio statistic.** [`lr_test()`](../reference/lr_test.md)
  now reports the standard `2 * (logLik_full - logLik_restricted)`
  statistic (and uses it for the bootstrap reference distribution).
  Statistics reported by earlier versions were half the correct value;
  p-values change accordingly but the qualitative conclusions in Randahl
  & Vegelius (2024) are unaffected. Degrees of freedom are now the
  number of design-matrix columns removed across components (so removing
  a four-level factor contributes three degrees of freedom).
- **Component vocabulary.** Model components are now named `"count"`,
  `"zero"`, `"evi"` and `"pareto"` everywhere
  ([`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`coefficient_extractor()`](../reference/coefficient_extractor.md),
  [`summary()`](https://rdrr.io/r/base/summary.html)). The old names
  `"nb"`, `"zi"` and `"evinf"` still work but emit a deprecation
  warning. `predict(type = )` additionally accepts `"zero"` for `"zi"`
  and `"evi"` for `"evinf"`.
- **[`tidy()`](https://generics.r-lib.org/reference/tidy.html) default**
  is now `component = "all"` (was `"zi"`), so a bare `tidy(model)` /
  `modelsummary(model)` shows every component. The `y.level` values from
  `tidy(component = "all")` are `zero`, `evi`, `count`, `pareto`.
- **Column renames** (old names kept as duplicates for this release
  only): `predict(type = "states")` columns are `pr_zero` / `pr_count` /
  `pr_evi`; `model$fitted$prob_pareto` / `posterior_pareto` become
  `prob_evi` / `posterior_evi`; the `props` / `resp` matrices are
  labelled `zero` / `count` / `evi`.
- **[`compare_models()`](../reference/compare_models.md)** returns the
  fitted model in `$model`; `$evzinb` remains as an alias. It now also
  accepts `evinb` objects (with `zinb_comparison` forced to `FALSE`).
- `generics` moved from `Depends` to `Imports`;
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) are
  re-exported, so [`library(broom)`](https://broom.tidymodels.org/) /
  [`library(generics)`](https://generics.r-lib.org) is no longer
  required.
- Dependencies `MLmetrics`, `stringr` and `stringi` removed.
- Minimum R version raised to 3.5 (data files re-serialised).

### Bug fixes

- [`compare_models()`](../reference/compare_models.md) fitted the
  bootstrapped ZINB with the zero-inflation formula for *both* model
  parts; it now uses the full `count | zero` formula, matching the
  full-sample fit.
- [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) no longer
  error on models fitted with `bootstrap = FALSE`; they return the point
  estimates with a message.
- `summary(p_value = "both")` now returns both the bootstrap and the
  approximate p-values (the approximate branch was previously
  unreachable).
- [`lr_test()`](../reference/lr_test.md) works on `evinb` objects (it
  passed the wrong data object before).
- Design matrices are built with
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) rather
  than `model.frame()[, -1]`, so factor and character covariates,
  interactions, [`poly()`](https://rdrr.io/r/stats/poly.html) / splines
  and in-formula transformations such as `log(x)` now work and are
  labelled correctly.
  [`na.omit()`](https://rdrr.io/r/stats/na.fail.html) is applied once to
  the union of all component variables, keeping the components
  row-consistent.
- User-supplied `init.Beta.NB` is no longer silently discarded when the
  NB and EVI formulas differ in length.
- [`evinb()`](../reference/evinb.md) bootstraps in the returned object
  are now named.
- The negative-probability guard in the predictor actually fires now.
- [`predict.nbboot()`](../reference/predict.nbboot.md) /
  [`predict.zinbboot()`](../reference/predict.zinbboot.md) are
  registered as S3 methods.
- [`summary()`](https://rdrr.io/r/base/summary.html) gains a `print`
  method; [`print.evzinb()`](../reference/print.evzinb.md) /
  [`print.evinb()`](../reference/print.evinb.md) show the correct
  component formulas plus `C_EV` and the count of observations at or
  above `C_EV`.
- [`glance()`](https://generics.r-lib.org/reference/glance.html) methods
  return unrounded values and gain `converged`, `n_bootstraps` and
  `n_failed_bootstraps` columns; `gm_evzinb` updated to match.
- Parallel backends are always unregistered on exit, and no “executing
  sequentially” / “Joining with `by`” messages are emitted.
- `run_evinb()`’s default `c.lim` matches
  [`evinb()`](../reference/evinb.md); `pdf.pl.type` is validated.
- The fitting routines check that the reported log-likelihood is the
  log-likelihood at the returned parameters and recompute `logLik` /
  `AIC` / `BIC` (with a warning) if not.
- `tidy(confint = )` is implemented (percentile or approximate
  intervals).
- [`revzinb_fit()`](../reference/revzinb_fit.md) /
  [`revinb_fit()`](../reference/revinb_fit.md) draw Pareto values in a
  single vectorised call.
- `evinb` objects no longer count the (fixed) zero-inflation
  coefficients as free parameters: `glance()$npar`, `AIC`, `BIC` and the
  approximate-test degrees of freedom are corrected accordingly.
- [`predict()`](https://rdrr.io/r/stats/predict.html) on `nbboot` /
  `zinbboot` objects with `pred = "original"` used a stray loop index
  and errored; it now predicts from the full-sample model.

### Documentation

- `inst/CITATION` and `inst/REFERENCES.bib` updated to *International
  Studies Quarterly* 68(4): sqae137 (2024), <doi:10.1093/isq/sqae137>.
- `hks`: `policeLag` and `militaryobserversLag` are now correctly
  described as UN police and military observers; all personnel counts
  are documented as being in thousands.
- `genevzinb` / `genevzinb2`: “independent” (not “dependent”)
  covariates; “EVZINB” spelling.
- `prune.c.range` documented consistently across all four fitting
  functions; `c.lim` reworded.
- `man/` regenerated with roxygen2 7.3.3; `src/a019_old.cpp` renamed to
  `src/evinf.cpp`; empty `src/coef_extractor.cpp` removed.
- All model-fitting examples wrapped in `\donttest{}` and reduced to
  `n_bootstraps = 5`, `multicore = FALSE`.
- `README` filled in.

## evinf 0.9.3

- Bug fixes.

## evinf 0.9.2

- [`predict()`](https://rdrr.io/r/stats/predict.html) can return the raw
  bootstrap draws (`return_bootstraps = TRUE`).

## evinf 0.9.1

- Added `prune.c.range` for thinning the candidate set of C when it
  contains many unique values.
- Informative error when every candidate value of C yields an infinite
  log-likelihood.
- Code formatting.

## evinf 0.9.0

- Package renamed from `evzinb` to `evinf`.
- [`revzinb_fit()`](../reference/revzinb_fit.md) /
  [`revinb_fit()`](../reference/revinb_fit.md) for drawing from a fitted
  model.
- Default parallel-processing behaviour of
  [`predict()`](https://rdrr.io/r/stats/predict.html) changed.
- Various minor fixes to non-standard evaluation and naming.

## evinf 0.8.0

- Initial CRAN submission.
