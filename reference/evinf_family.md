# Model family for evzinb() / evinb() (round9 E.0)

Specifies the distributional family of the count state (`count`) and of
the zero state (`zero`). One object, so later additions (a
truncated-count state, a geometric count) do not add more arguments to
[`evzinb()`](evzinb.md) / [`evinb()`](evinb.md).

## Usage

``` r
evinf_family(
  count = c("nbinom", "poisson"),
  zero = c("mixture", "hurdle"),
  ev = c("pareto", "gpd")
)
```

## Arguments

- count:

  `"nbinom"` (the default; a negative-binomial count state) or
  `"poisson"` (a Poisson count state – `Alpha.NB` is dropped entirely:
  not in `par.all`, not in
  [`coef()`](https://rdrr.io/r/stats/coef.html)/
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)/[`confint()`](https://rdrr.io/r/stats/confint.html)/[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  shown as absent (not `NA`) in
  [`summary()`](https://rdrr.io/r/base/summary.html)/[`glance()`](https://generics.r-lib.org/reference/glance.html)).

- zero:

  `"mixture"` (the default; the existing zero-inflation mixture, where a
  zero can come from either the zero state or the count state) or
  `"hurdle"` (the zero state owns every zero and the count state is
  zero-truncated; [`evzinb()`](evzinb.md) only – [`evinb()`](evinb.md)
  has no zero state to hurdle over and errors if asked for one).

- ev:

  The extreme-value state's distribution above \\C\_{EV}\\: `"pareto"`
  (the default; the discretised Pareto with \\P(Y \ge y) = (C\_{EV} /
  y)^{\alpha}\\) or `"gpd"` (a discretised generalized Pareto, \\P(Y
  \ge y) = (\kappa / (y - C\_{EV} + \kappa))^{\alpha}\\, with a scale
  \\\kappa = C\_{EV} \exp(z'\delta)\\ modelled by `formula_scale` in
  [`evzinb()`](evzinb.md) / [`evinb()`](evinb.md); \\\delta = 0\\ is the
  Pareto model). `"gpd"` is **experimental** in evinf 1.1.0; see the
  section below.

## Value

An object of class `"evinf_family"`: a list with elements `count`,
`zero` and `ev`.

## Details

**Sign convention against `pscl`** (round10 0.9, review §7): for
`zero = "hurdle"`,
[`hurdle`](https://rdrr.io/pkg/pscl/man/hurdle.html)'s zero-hurdle
component models \\P(Y \> 0)\\, while evinf's zero-state coefficients
model \\P(\text{zero state})\\ directly – so a fitted
`evzinb(family = evinf_family(zero = "hurdle"))` model's zero
coefficients (`Beta.multinom.ZC`) are the exact negatives of the
corresponding `pscl::hurdle(..., dist = "negbin")` zero coefficients,
everything else about the fit being equal (verified in `test-hurdle.R`).
[`compare_models`](compare_models.md)`(hurdle_comparison = TRUE)` fits
exactly that
[`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) competitor;
[`tidy()`](https://generics.r-lib.org/reference/tidy.html)/
[`coefficient_extractor()`](coefficient_extractor.md) on its `$hurdle`
slot report the zero component negated onto this same \\P(\text{zero
state})\\ scale (round13 C1), so a side-by-side coefficient table reads
directly – `coef(cmp$hurdle$full_run)` gives `pscl`'s own, unnegated,
coefficients. See its `hurdle_comparison` argument for the same
sign-convention note. This is a clean reparameterisation because a
hurdle's zero state owns every zero outright. `zero = "mixture"` (the
default) has no such simple relationship to
[`zeroinfl`](https://rdrr.io/pkg/pscl/man/zeroinfl.html)'s
zero-inflation coefficients: a mixture's zeros can also arise from the
count state, so the two models' zero components are not a
reparameterisation of each other.

## The generalized Pareto EV state (`ev = "gpd"`, evinf 1.1.0)

**The model.** Above the threshold \\u = C\_{EV}\\ the EV state is a
discretised generalized Pareto, \$\$P(Y \ge y \mid EV, x_i) =
\left(\frac{\kappa_i}{y - u + \kappa_i}\right)^{\alpha_i}, \quad y \ge
u,\$\$ with the shape \\\alpha_i = \exp(x_i'\beta\_{PL})\\
(`formula_pareto`, as for the Pareto) and the scale \\\kappa_i = u
\exp(z_i'\delta + \mathrm{offset}\_i)\\ (`formula_scale`, intercept-only
by default; component `"scale"` in
[`coef()`](https://rdrr.io/r/stats/coef.html)/[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
block `Beta.Scale`). In extreme-value notation the shape is \\\xi =
1/\alpha\\ and the scale \\\sigma = \kappa/\alpha\\;
`predict(type = "ev_params")` returns all of them per row.

**A deliberate restriction: \\\xi \> 0\\.** The log link on \\\alpha\\
keeps \\\xi = 1/\alpha \> 0\\: a bounded tail (\\\xi \< 0\\) and an
exactly exponential one (\\\xi = 0\\) are excluded. That is
substantively right for counts such as fatalities, and it avoids the
non-regular likelihood of a support endpoint that depends on the
parameters. The exponential tail is reached only as a limit (\\\kappa
\to \infty\\ with \\\alpha/\kappa\\ fixed), and `kappa_ceiling` is where
a fit stops near it (see the bounds below).

**Nesting.** At \\\delta = 0\\, \\\kappa_i = u\\ and the survivor is
\\(u/y)^{\alpha_i}\\: the Pareto EV state of `ev = "pareto"`, exactly,
so \\\beta\_{PL}\\ keeps its meaning and
[`lr_test`](lr_test.md)`(restrict = "pure_pareto")` tests the Pareto
against the generalized Pareto.

**What the coefficients mean.** In continuous approximation the EV
state's exceedance quantiles are \$\$y_p - u = \kappa_i \left\[(1 -
p)^{-1/\alpha_i} - 1\right\].\$\$ A one-unit change in a covariate acts
as follows:

|  |  |  |
|----|----|----|
| block | effect | analogy |
| \\\delta_k\\ (scale, `formula_scale`) | multiplies *every* exceedance quantile \\y_p - u\\, and the mean excess at \\u\\, by \\\exp(\delta_k)\\, holding \\\alpha\\ fixed | an accelerated-failure-time effect on the excess: events above the threshold are uniformly, proportionally larger |
| \\\beta\_{PL,k}\\ (tail, `formula_pareto`) | multiplies \\\alpha\\ by \\\exp(\beta\_{PL,k})\\; the effect on quantiles grows with \\p\\, so it moves catastrophic events much more than moderately large ones | as in the Pareto model, now net of scale |

This splits "does X make extreme events worse?" into two questions: *are
extreme events bigger across the board* (the scale), and *are
catastrophic events more likely relative to merely large ones* (the
tail)? The Pareto model can only answer the second, and absorbs any
answer to the first into it.

**The mean-excess reading.** For \\\alpha \> 1\\, the EV state's mean
excess over a level \\v \ge u\\ is \$\$E\[Y - v \mid Y \> v, EV\] =
\frac{\kappa + v - u}{\alpha - 1}.\$\$ Under the Pareto (\\\kappa = u\\)
the mean-excess line \\v/(\alpha - 1)\\ runs through the origin; the
generalized Pareto lets it have a non-zero intercept. The scale
intercept \\\delta_0\\ thus tests whether the mean-excess line runs
through the origin, a quantity familiar from mean-excess plots.

**Reading the scale level.** \\\kappa/C\_{EV}\\ sets how fast the tail
settles into its power law above the threshold:

|  |  |  |
|----|----|----|
| \\\kappa / C\_{EV}\\ | survivor on log-log axes | reading |
| \\= 1\\ (\\\delta = 0\\) | a straight line from \\C\_{EV}\\ | the Pareto: the power law starts at the threshold |
| \\\< 1\\ | falls steeply just above \\C\_{EV}\\, then straightens | many EV-state values near the threshold, more mass at \\C\_{EV}\\ itself |
| \\\> 1\\ | flat just above \\C\_{EV}\\, steepening later | EV-state values spread well above the threshold before the power law takes over |
| large (at `kappa_ceiling`) | bending down throughout | close to a geometric (exponential) tail, rate \\\alpha/\kappa\\: no power law in range |

The median excess over \\C\_{EV}\\ in the EV state is
\\\kappa_i(2^{1/\alpha_i} - 1)\\, proportional to \\\kappa_i\\. The
shape \\\alpha_i\\ still governs the far tail (moments exist below
\\\alpha_i\\). `plot(type = "ev_survival")` draws the fitted survivor
against the data.

**Bounds on the scale.**
[`evinf_control`](evinf_control.md)`(kappa_floor = 0.1)` keeps
\\\kappa_i \ge 0.1\\ C\_{EV}\\: as \\\kappa \to 0\\ the EV state
collapses onto a spike at \\C\_{EV}\\ (\\P(Y = C\_{EV} \mid EV) = 1 -
(\kappa/(\kappa + 1))^{\alpha} \to 1\\), which the likelihood can chase
on a heaped threshold value; the floor caps that mass (about 0.17 at
\\C\_{EV} = 50\\, \\\alpha = 1\\). `kappa_ceiling = 1e3` keeps
\\\kappa_i \le 1000\\ C\_{EV}\\: with \\\alpha/\kappa\\ fixed and
\\\kappa \to \infty\\ the generalized Pareto tends to a geometric tail,
which this parametrisation reaches only as a limit, so without a bound
the fit drifts along it. Both bounds are relative to \\C\_{EV}\\ and
bind on the exceedances only, the rows with \\y_i \ge C\_{EV}\\ (in a
bootstrap replicate, the resample's, with their multiplicity): only they
carry EV-state likelihood. A row below \\C\_{EV}\\ never enters the EV
likelihood, so its \\\kappa_i\\ is an extrapolation of the scale's
covariates; bounding it would let the covariate values of rows the EV
state does not see truncate the scale coefficients. (Until round 15b
every row was bounded: on `hks` with
`formula_scale = ~ log1p(troopLag)`, 57% of the usable bootstrap
replicates then sat at the ceiling, every one of them through one to
four rows below \\C\_{EV}\\ with the largest troop deployments.)
[`predict()`](https://rdrr.io/r/stats/predict.html) does not clamp such
rows; [`check_evinf()`](check_evinf.md) counts them. A fit at either
bound is converged and usable, and [`check_evinf()`](check_evinf.md),
[`glance()`](https://generics.r-lib.org/reference/glance.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) report it; when more
than 10% of the usable bootstrap replicates sit at a bound, the
bootstrap intervals say so (see [`confint.evzinb`](confint.evzinb.md)).

**The jump at the threshold is kept.** The model is a mixture, not a
splice: the count state has mass above \\C\_{EV}\\ too, and the jump of
the mixture's pmf at \\C\_{EV}\\ is the EV state's mass at its lower
edge, \\\pi\_{EV} f\_{EV}(C\_{EV})\\, for a Pareto and a generalized
Pareto alike. The jump is kept because it is what identifies \\C\_{EV}\\
in the profile, and what distinguishes the EV state from the count
state's tail. (A spliced model, with every observation above the
threshold in the tail and the density continuous there, would give up
the EV state and its covariate-dependent membership; a smooth-onset EV
state is a larger redesign.) As a consequence `ev = "pareto"` reproduces
evinf 1.0.0 exactly and the states keep the meaning they have in the
Pareto model.

**Status: experimental.** [`print()`](https://rdrr.io/r/base/print.html)
marks a gpd fit as such. Its estimation, prediction, simulation,
inference and diagnostics are complete and tested, but the defaults (the
bounds, the intercept-only scale, the \\C\_{EV}\\ search) have been
checked on simulations and `hks` only; they may change in a later
release as experience with real data accumulates. The scale and
\\C\_{EV}\\ trade off against each other, so a gpd fit's \\C\_{EV}\\
profile is flatter than the Pareto's ([`check_evinf()`](check_evinf.md)
flags a flat one), and the bootstrap intervals of a gpd fit undercover
somewhat (see the next section, and `ci_type` in
[`tidy.evzinb`](tidy.evzinb.md)). The default family stays
`ev = "pareto"`.

## When to use `ev = "gpd"`

The numbers below come from the package's own simulations (rounds 14, 15
and 15b; `inst/sim/round15_gpd_sim.R`) and from `hks`; they describe
those designs, not every data set.

**The scale is weakly identified with few EV-state observations.**
Design: [`evinf_bench_data`](evinf_bench_data.md)`(n, ev = "gpd")`,
\\C\_{EV} = 50\\, shape \\\beta\_{PL} = (0.6, 0.15)\\ on `x1`, scale
\\\delta = (0.5, 0.4)\\ on `x2`, fitted with the default profile search,
200 replicates, 95% bootstrap intervals. At \\n = 2000\\ (about 96
EV-state observations) the shape and scale intercepts were biased upward
by +0.22 and +0.24 on average (medians +0.09 and +0.11), and percentile
intervals covered them in 0.835 and 0.87 of replicates, the scale slope
in 0.91; `"normal"` intervals covered 0.955, 0.965 and 0.92. At \\n =
10000\\ (about 470) the intercepts' bias was +0.04 and +0.06, and normal
intervals covered 0.925–0.97 (percentile 0.87–0.925; round 15, before
the bounds moved to the exceedances, which changed the \\n = 2000\\
figures by at most 0.015).

**An unneeded scale costs precision.** On data from the Pareto model
(the same design with \\\delta = 0\\, \\n = 2000\\), a gpd fit with
`formula_scale = ~ 1` biased the shape intercept by +0.20 (percentile
coverage 0.86), against +0.01 (0.93) for the Pareto fit.

**A covariate on the scale needs many exceedances.** On `hks` (about 100
observations at or above \\C\_{EV} = 195\\),
`formula_scale = ~ log1p(troopLag)` gives a scale slope of 1.18, but in
54% of the usable bootstrap replicates the slope runs on (median 3.1)
until one to four exceedances with the largest deployments reach
`kappa_ceiling`; the bootstrap intervals then say so.

**Suggested order.** Fit the Pareto model first; test it with
[`lr_test`](lr_test.md)`(m_gpd, restrict = "pure_pareto")`, whose size
was 0.065–0.070 at a nominal 5% in the null design above (somewhat
liberal); add covariates to the scale only with many exceedances; and
prefer `"normal"` bootstrap intervals (`type` in
[`confint.evzinb()`](confint.evzinb.md), `ci_type` in
[`tidy()`](https://generics.r-lib.org/reference/tidy.html)), which
covered closer to nominal than `"percentile"` in these simulations.

## Examples

``` r
evinf_family()
#> <evinf_family>
#>   count: nbinom
#>   zero:  mixture
#>   ev:    pareto
evinf_family(count = "poisson")
#> <evinf_family>
#>   count: poisson
#>   zero:  mixture
#>   ev:    pareto
evinf_family(ev = "gpd")
#> <evinf_family>
#>   count: nbinom
#>   zero:  mixture
#>   ev:    gpd

# \donttest{
# A generalized Pareto EV state with an intercept-only scale.
data(sim_evzinb)
m_gpd <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE,
                family = evinf_family(ev = "gpd"),
                control = evinf_control(c_search = "ascent"))
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(m_gpd, component = "scale")
#> (Intercept) 
#>   0.1952024 
head(predict(m_gpd, type = "ev_params"))
#> # A tibble: 6 × 5
#>   alpha kappa kappa_ratio    xi sigma
#>   <dbl> <dbl>       <dbl> <dbl> <dbl>
#> 1  5.96  60.8        1.22 0.168  10.2
#> 2  3.70  60.8        1.22 0.270  16.4
#> 3  2.71  60.8        1.22 0.369  22.4
#> 4  2.30  60.8        1.22 0.435  26.4
#> 5  2.31  60.8        1.22 0.433  26.3
#> 6  1.94  60.8        1.22 0.515  31.3
lr_test(m_gpd, restrict = "pure_pareto")
#> # A tibble: 1 × 7
#>   vars        loglik_full loglik_restricted    df statistic  prob gpd_refit
#>   <chr>             <dbl>             <dbl> <int>     <dbl> <dbl> <lgl>    
#> 1 pure_pareto      -2431.            -2431.     1    0.0647 0.799 FALSE    
# }
```
