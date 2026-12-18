# Simulated example data from an EVINB model

The package's example data for [`evinb()`](evinb.md): 1,000 draws from
an EVINB model (a count state and an extreme-value state, no zero state)
with known true parameters. It uses the covariates of
[`sim_evzinb`](sim_evzinb.md) (the same seed draws the same covariates)
and the same count, EV-state and Pareto parameters. The data-generating
process lives in code
([`evinf_bench_data`](evinf_bench_data.md)`(model = "evinb", scenario = "example")`),
and `data-raw/sim_evinb.R` in the package sources reproduces the data
set.

## Usage

``` r
sim_evinb
```

## Format

A tibble with 1,000 rows and 6 columns:

- y:

  The count outcome.

- x1, x2:

  Continuous covariates, standard normal.

- x3:

  A binary covariate, Bernoulli(0.5).

- g:

  A factor with levels `"a"`, `"b"`, `"c"`, drawn with equal
  probability. It has no effect on `y`.

- exposure:

  A log-normal exposure, \\\log(exposure) \sim N(0, 0.5^2)\\, entering
  the count state's mean multiplicatively: fit it with
  `offset(log(exposure))` in `formula_nb`.

## Data-generating process

Each observation is in one of two latent states; the EV state has the
log-odds below against the count state. The coefficients are on the
scale [`coef()`](https://rdrr.io/r/stats/coef.html) reports.

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| Component | (Intercept) | x1 | x2 | x3 |  |
| Count state, \\\log\mu\\ | 1 | 0.5 | -0.3 | 0.2 | \\+ \log(exposure)\\ |
| EV state, log-odds against count | -3.1 | 0.6 | 0 | 0.4 |  |
| Pareto shape, \\\log\alpha\_{PL}\\ | 0.9 | -0.3 | 0.2 | 0 |  |

- The count state is negative binomial with mean \\\mu\\ and dispersion
  \\\alpha\_{NB} = 0.5\\ (variance \\\mu + 0.5\mu^2\\).

- The EV state is a discretised Pareto tail, \\y = \lfloor C
  U^{-1/\alpha\_{PL}} \rfloor\\ with \\U\\ uniform and threshold \\C =
  50\\, so every EV-state observation is at least 50.

- `g` has no effect in any component.

Without a zero state in the denominator of the state probabilities, the
same EV-state log-odds give a larger EV share than in `sim_evzinb`: 6.1%
expected. Realised in this draw: 63 observations (6.3%) are in the EV
state; 64 observations are at or above \\C = 50\\, and 17.7% of `y` are
0.

## Reproducing the data


    evinf_bench_data(1000, seed = 1, model = "evinb", scenario = "example")

returns a tibble [`identical()`](https://rdrr.io/r/base/identical.html)
to `sim_evinb`; `latent = TRUE` adds each observation's true state.

## See also

[`sim_evzinb`](sim_evzinb.md),
[`evinf_bench_data`](evinf_bench_data.md).

## Examples

``` r
summary(sim_evinb)
#>        y                 x1                 x2                 x3       
#>  Min.   :   0.00   Min.   :-3.00805   Min.   :-3.25322   Min.   :0.000  
#>  1st Qu.:   1.00   1st Qu.:-0.69737   1st Qu.:-0.68967   1st Qu.:0.000  
#>  Median :   3.00   Median :-0.03532   Median :-0.03448   Median :1.000  
#>  Mean   :  11.49   Mean   :-0.01165   Mean   :-0.01626   Mean   :0.502  
#>  3rd Qu.:   6.00   3rd Qu.: 0.68843   3rd Qu.: 0.73734   3rd Qu.:1.000  
#>  Max.   :1511.00   Max.   : 3.81028   Max.   : 3.63957   Max.   :1.000  
#>  g          exposure     
#>  a:344   Min.   :0.1570  
#>  b:307   1st Qu.:0.7199  
#>  c:349   Median :0.9983  
#>          Mean   :1.1194  
#>          3rd Qu.:1.3784  
#>          Max.   :4.0206  
# \donttest{
m <- evinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
           data = sim_evinb, bootstrap = FALSE)
#> evinf: using a data-driven candidate range for C_EV: [3, 157]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(m)
#>  count_(Intercept)           count_x1           count_x2           count_x3 
#>          1.0257552          0.4904379         -0.3412267          0.2077235 
#>    evi_(Intercept)             evi_x1             evi_x2             evi_x3 
#>         -3.3086816          0.7631814          0.1590937          0.6062221 
#> pareto_(Intercept)          pareto_x1          pareto_x2          pareto_x3 
#>          1.0745344         -0.2365833          0.4198624         -0.2494776 
#>           alpha_nb               c_ev 
#>          0.5037075         50.0000000 
# }
```
