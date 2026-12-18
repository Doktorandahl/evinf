## R CMD check results

0 errors | 1 warning | 3 notes (local `R CMD check --as-cran` of the 1.1.0
tarball, macOS arm64, R 4.5, Apple clang 21)

* The warning ("checking whether package 'evinf' can be installed") is a
  compiler-flag warning from R's own bundled header
  (`R_ext/Boolean.h: unknown warning group '-Wfixed-enum-extension'`):
  this machine's clang does not recognise a pragma emitted by a newer R
  install. It does not come from this package's code and is not expected on
  CRAN's build machines.
* "CRAN incoming feasibility": new maintainer. The maintainer's e-mail
  address has changed (see below); CRAN will contact the old address.
* "checking for future file timestamps": "unable to verify current time" is
  a local network limitation.
* "checking HTML version of manual": "Skipping checking math rendering:
  package 'V8' unavailable" is a local limitation.

Check time: about 195 s in all, of which examples with `--run-donttest`
37 s and tests 90 s (bootstrap-heavy test files are `skip_on_cran()`; the
full suite runs on CI with `NOT_CRAN=true`). The tarball is 1.8 MB;
`inst/sim` holds four simulation scripts and no output files.

## Test environments

* local: macOS arm64, R 4.5, `R CMD check --as-cran`
* GitHub Actions, R CMD check: ubuntu-latest (R release, oldrel-1, and 4.3),
  windows-latest (release), macos-latest (release)
* R-hub: linux (R-devel), windows (R-devel)

## Changes since the last CRAN release (0.8.10)

This is the first CRAN release since 0.8.10 (2024). 0.9.x, 0.10.0, 0.11.0
and 1.0.0 were development versions never released to CRAN, so everything
below is, as far as CRAN is concerned, a change since 0.8.10 -- not a
changelog for a single prior release. The full per-version detail is in
`NEWS.md` (the `# evinf 1.0.0` section records everything up to 1.0.0; the
`# evinf 1.1.0` section what 1.1.0 adds); this is the arc:

* **A generalized Pareto extreme-value state (new in 1.1.0,
  experimental):** `evinf_family(ev = "gpd")` with a modelled scale
  (`formula_scale`, after `family` in the argument list, so every
  argument 0.8.10 had keeps its position), carried through prediction,
  simulation, inference (`lr_test(restrict = "pure_pareto")`), tidiers,
  diagnostics and plots. The default, `ev = "pareto"`, is the 0.8.10 model.
* **The C_EV search:** C_EV is found by an exact profile of the
  likelihood over a data-driven candidate range (`c_search = "profile"`,
  the default) rather than the coordinate ascent alone, with the ascent
  kept as an option and for bootstrap replicates. The EM's convergence
  rule and M-step changed with it. **Default fits therefore differ from
  0.8.10's.** `NEWS.md` gives the settings that restore the old search
  (`c_search = "ascent"`, `c.lim = evinf_c_lim_legacy(y)`,
  `max.diff.par = 0.01`); with the EM changes since, they come close to the
  old fits but not bit-for-bit (`genevzinb2`: -254.0307 against -254.0339
  at the same C_EV).
* **Example data:** `sim_evzinb` and `sim_evinb`, with recorded true
  parameters, replace `genevzinb`/`genevzinb2` in the examples; the latter
  stay exported, superseded, and are removed in 1.2.0 at the earliest.
* **Bootstrap intervals:** `confint()`/`predict()` take
  `ci_type`/`type` (`"percentile"`, `"basic"`, `"normal"`, `"bc"`).

* **Parallel backend:** `foreach`/`doParallel`/`doRNG` replaced by
  `future`/`furrr` (`multicore`/`ncores` arguments, `future::plan()`).
  Bootstrap resamples for a given seed differ from 0.8.10 (the resampling
  distribution itself is unchanged). Chunked scheduling and a runtime
  projection message were added for large bootstrap counts.
* **Model families:** `evinf_family()` generalises the count process
  (negative binomial or Poisson) and the zero process (zero-inflation
  mixture or hurdle); `compare_models()` gained matching Poisson/ZIP
  competitor baselines, and (round12) a `pscl::hurdle()` competitor
  alongside the existing ZINB/ZIP one for a hurdle-family fit.
* **Weights and offsets:** `weights =` on `evzinb()`/`evinb()`, carried
  through bootstrap resampling, `lr_test()`'s restricted refits, and every
  `compare_models()` competitor fit (including winsorised/razorised
  variants and their own bootstrap refits). `offset()` is supported in each
  model component's formula and is preserved through formula reduction
  (`lr_test()`) and competitor-formula construction (`compare_models()`).
* **Panel/time-series resampling:** `bootstrap_scheme =` adds
  `"cluster"`/`"moving_block"`/`"stationary"` resampling (`block =`/
  `time =`) alongside the original i.i.d. bootstrap, with validation that
  fires before fitting rather than surfacing as every replicate failing;
  `add_bootstraps()` extends a fit's replicates.
* **Diagnostics:** `evinf_control(n_starts = )` for multi-start EM fits
  (guards against the likelihood's local optima), `plot(type = "trace")`,
  and `check_evinf()`, a single diagnostic report over convergence,
  `C_EV` boundary behaviour, the fitted Pareto shape floor, and bootstrap
  health.
* **Forecasting types:** `predict()` gained `type = "distribution"`
  (the full predictive pmf), `"quantile"` (vectorised over several
  probabilities at once), `"exceedance"` (`P(Y >= k)`), and `"draws"`
  (predictive samples, optionally propagating bootstrap parameter
  uncertainty), all built on one family-aware predictive-distribution
  backbone shared with `residuals()`, `simulate()` and `classify_states()`.
  `predict(type = "explog")` gained `clamp_alpha_pl` (round11 A4) after a
  release-blocking review found the type could silently return an
  astronomical or infinite value on a collapsed fitted Pareto shape.
* **Ecosystem integrations:** `marginaleffects` (`get_predict()` for the
  new prediction types), `augment()` (the `broom`/`generics` convention),
  `emmeans` (count-component basis, via delayed S3 registration), and
  `modelsummary` tables via `tidy()`/`glance()`.
* **Numerous EM correctness fixes:** a numerically stable log-space
  likelihood, guarded Hessian solves in the C++ optimiser, capped profiling
  loops, and a hardened `lr_test()` formula-reduction path -- offsets and
  no-intercept specifications preserved through formula reduction (round10),
  and the reduction no longer crashes on R < 4.4 when a component's every
  term is dropped (round12, with a CI job now pinned to the package's
  declared R floor to catch this class of regression) -- and (round11) a
  `predict()` argument-validation pass that rejects unknown arguments and
  warns on ones irrelevant to the requested `type`. Default (unweighted)
  fits matched 0.8.10 until the C_EV search changed (see above).
* **Breaking changes:** `compare_fit()`'s paired-bootstrap sign convention
  flipped to `evinf - compared`; default `conf_level` for `predict()`/
  `marginal_effects()` changed from 0.9 to 0.95 (matching `confint()`/
  `tidy()`); the legacy `object$fitted$y.hat.pl_*` fields were dropped in
  favour of `predict()`/`fitted()`. See `NEWS.md` for the complete list.
* **Dropped dependencies:** `mistr`, `foreach`, `doParallel`, `doRNG`,
  `MLmetrics`, `stringr`, `stringi`.
* **New dependencies:** `future`, `furrr`, `parallelly`, `progressr`.

## Maintainer e-mail change

The maintainer's e-mail address has changed from `david.randahl@pcr.uu.se`
to `david.randahl@fhs.se`. CRAN will contact the old address to confirm
this submission.

## Reverse dependencies

`evinf` has no reverse dependencies on CRAN, verified with
`tools::package_dependencies("evinf", reverse = TRUE, db = available.packages())`
(returned `character(0)`).
