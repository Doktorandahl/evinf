# Simulate data from an EVZINB or EVINB model with known true parameters

The generator behind the package's simulated data sets. It draws `n`
observations from an EVZINB (`model = "evzinb"`) or EVINB
(`model = "evinb"`) mixture with fixed true parameters, chosen by
`scenario` and overridable through `params`.

## Usage

``` r
evinf_bench_data(
  n = 1000,
  seed = 1,
  model = c("evzinb", "evinb"),
  scenario = c("bench", "example"),
  params = NULL,
  latent = FALSE,
  ev = c("pareto", "gpd"),
  scale = NULL
)
```

## Arguments

- n:

  Number of observations.

- seed:

  The seed, `1` by default, so the same call always returns the same
  data. The caller's `.Random.seed` is left untouched (the same
  convention as
  [`simulate()`](https://rdrr.io/r/stats/simulate.html)/`predict(type = "draws")`).
  `NULL` draws from the caller's RNG stream instead, which is not
  reproducible unless the caller sets a seed first.

- model:

  `"evzinb"` (zero, count and extreme-value states) or `"evinb"` (no
  zero state). An `"evinb"` data set uses the same covariates and count,
  extreme-value and Pareto parameters as the `"evzinb"` one of the same
  scenario.

- scenario:

  `"bench"` or `"example"`; see Details.

- params:

  `NULL`, or a named list overriding any of the scenario's defaults:
  `beta_nb`, `alpha_nb`, `beta_zc`, `beta_ev`, `beta_pl`, `C`, and for
  `"example"` `exposure_meanlog`, `exposure_sdlog`. Coefficient vectors
  are named `"(Intercept)"`, `"x1"`, `"x2"`, `"x3"`; a partial vector
  overrides only the coefficients it names.

- latent:

  If `TRUE`, add a column `state` with each observation's true latent
  state (`"zero"`, `"count"` or `"evi"`).

- ev:

  The extreme-value state's distribution: `"pareto"` (the default; the
  data are exactly those of earlier versions) or `"gpd"`, a discretised
  generalized Pareto with the same threshold \\C\\ and shape, and scale
  \\\kappa = C \exp(x'\delta)\\ (see
  [`evinf_family()`](evinf_family.md)). The draws use the same random
  numbers as the Pareto ones, so at \\\delta = 0\\ the two data sets are
  identical.

- scale:

  The scale coefficients \\\delta\\ of `ev = "gpd"`: `NULL` for the
  default \\\delta\\, `(Intercept)` 0.5 and `x2` 0.4 (so \\\kappa / C\\
  has median about 1.65 and varies with a covariate the Pareto shape
  does not use), or a numeric vector named from `"(Intercept)"`, `"x1"`,
  `"x2"`, `"x3"`, overriding the coefficients it names. Ignored for
  `ev = "pareto"`.

## Value

A tibble with columns `y`, `x1`, `x2`, `x3`; under `"example"` also `g`
and `exposure`; with `latent = TRUE` also `state`.

## Details

- `scenario = "bench"` is the benchmark DGP of
  `inst/bench/bench_evinf.R` and scale testing: covariates `x1`, `x2`,
  `x3`, all N(0, 1).

- `scenario = "example"` is the DGP of the example data sets
  [`sim_evzinb`](sim_evzinb.md) and [`sim_evinb`](sim_evinb.md):
  covariates `x1`, `x2` (N(0, 1)), `x3` (Bernoulli(0.5)), a three-level
  factor `g` with no effect, and an exposure for `offset(log(exposure))`
  in the count component.

The states are drawn from a multinomial logit with the count state as
the baseline: the zero state (`evzinb` only) with log-odds
\\x'\beta\_{ZC}\\, the extreme-value state with log-odds
\\x'\beta\_{EV}\\. The count state is negative binomial with \\\mu =
\exp(x'\beta\_{NB})\\ (times `exposure` under `"example"`) and
dispersion \\\alpha\_{NB}\\, the extreme-value state a discretised
Pareto tail with threshold \\C\\ and shape \\\alpha\_{PL} =
\exp(x'\beta\_{PL})\\. Coefficients are on the same scale as
[`coef()`](https://rdrr.io/r/stats/coef.html) reports them.

True parameters of `scenario = "bench"`:

|                              |             |      |      |     |
|------------------------------|-------------|------|------|-----|
| Component                    | (Intercept) | x1   | x2   | x3  |
| Count, \\\log\mu\\           | 1.5         | 0.4  | -0.3 | 0.2 |
| Zero state, log-odds         | -0.5        | 0.8  | -0.5 | 0   |
| EV state, log-odds           | -2.5        | 0.5  | 0    | 0.3 |
| Pareto, \\\log\alpha\_{PL}\\ | 0.6         | 0.15 | 0    | 0   |

with \\\alpha\_{NB} = 0.8\\ and \\C = 50\\. For those of
`scenario = "example"` see [`sim_evzinb`](sim_evzinb.md).

## See also

[`sim_evzinb`](sim_evzinb.md), [`sim_evinb`](sim_evinb.md)

## Examples

``` r
d <- evinf_bench_data(200)
# The call that reproduces the bundled sim_evzinb (bit-for-bit on the
# platform that wrote it; elsewhere rnorm() can differ in the last bit):
all.equal(evinf_bench_data(1000, seed = 1, scenario = "example"),
          sim_evzinb)
#> [1] TRUE
# A heavier tail:
d2 <- evinf_bench_data(500, scenario = "example",
                       params = list(beta_pl = c("(Intercept)" = 0)))
# A generalized Pareto tail (scale varying with x2):
d3 <- evinf_bench_data(500, seed = 2, ev = "gpd")
# \donttest{
m <- evzinb(y ~ x1 + x2 + x3, data = d, bootstrap = FALSE)
#> evinf: using a data-driven candidate range for C_EV: [4, 26]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
# }
```
