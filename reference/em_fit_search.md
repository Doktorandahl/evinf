# Fit with the C_EV search control\$c_search asks for (round13d B1)

With `control$c_search = "ascent"`, exactly [`em_fit()`](em_fit.md).
With `"profile"` (the default since round 13e), first the exact profile
likelihood in \\C\_{EV}\\ is computed (the EM run to convergence at each
candidate): over a coarse grid plus a refinement for the full sample
(`full_sample = TRUE`), over a window around `ini.val$C` for a bootstrap
replicate. Then [`em_fit()`](em_fit.md) runs from the best point found,
and its conditional `c_profile` is replaced by the exact one.

## Usage

``` r
em_fit_search(
  y,
  x.obj,
  ini.val,
  control,
  model = c("evzinb", "evinb"),
  full_sample = TRUE,
  family = evinf_family(),
  announce = NULL
)
```

## Arguments

- y:

  Numeric response vector.

- x.obj:

  List of raw component design matrices (elements `X.multinom.ZC`,
  `X.multinom.PL`, `X.NB`, `X.PL`, each a numeric matrix \\n \times p\\
  without an intercept column or `NULL`; optional `offset.nb`).

- ini.val:

  List of starting values (`Beta.multinom.ZC`, `Beta.multinom.PL`,
  `Beta.NB`, `Alpha.NB`, `Beta.PL`, `C`).

- control:

  An [`evinf_control`](evinf_control.md) object.

- model:

  `"evzinb"` (all three latent states free) or `"evinb"` (the
  zero-inflation component is switched off: its coefficients are held at
  `ini.val$Beta.multinom.ZC` in the convergence phase and in every
  \\C\_{EV}\\ profile).

- full_sample:

  `TRUE` for the full-sample fit, `FALSE` for a bootstrap replicate.
  Controls only whether a `max.c.iter` cap-out emits a
  [`warning()`](https://rdrr.io/r/base/warning.html) (bootstrap
  replicates already record it via `converge` / `c_converged` without
  one).

- family:

  An [`evinf_family()`](evinf_family.md) object (round9 E.1); the
  default reproduces today's NB/mixture model exactly. For
  `count = "poisson"`, `Alpha.NB` is dropped from `par.all`.

- announce:

  `NULL`, or a function of `(sequential, t_ascent)` that the full-sample
  profile search calls once it has timed its ascent and decided whether
  to run in this process (round13h C1;
  [`evinf_run_starts()`](evinf_run_starts.md) passes one for a verbose
  fit).

## Value

[`em_fit()`](em_fit.md)'s return list; under `"profile"` with
`c_profile` the exact profile (columns `c`, `loglik`, `converged`,
`min_alpha_pl`, `n_ge_C`, `capped`, `abandoned`) and
`c_profile_type = "exact"`.
