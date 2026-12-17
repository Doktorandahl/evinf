# Simulated example data from an EVZINB model

The package's example data for [`evzinb()`](evzinb.md): 1,000 draws from
an EVZINB model with known true parameters, so a fit can be checked
against the truth. The data-generating process lives in code
([`evinf_bench_data`](evinf_bench_data.md)`(scenario = "example")`), and
`data-raw/sim_evzinb.R` in the package sources reproduces the data set.

## Usage

``` r
sim_evzinb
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

Each observation is in one of three latent states, drawn from a
multinomial logit with the count state as the baseline. The coefficients
are on the scale [`coef()`](https://rdrr.io/r/stats/coef.html) reports.

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| Component | (Intercept) | x1 | x2 | x3 |  |
| Count state, \\\log\mu\\ | 1 | 0.5 | -0.3 | 0.2 | \\+ \log(exposure)\\ |
| Zero state, log-odds against count | -1 | 0 | 0.5 | 0 |  |
| EV state, log-odds against count | -3.1 | 0.6 | 0 | 0.4 |  |
| Pareto shape, \\\log\alpha\_{PL}\\ | 0.9 | -0.3 | 0.2 | 0 |  |

- The count state is negative binomial with mean \\\mu\\ and dispersion
  \\\alpha\_{NB} = 0.5\\ (variance \\\mu + 0.5\mu^2\\).

- The zero state is a structural zero.

- The EV state is a discretised Pareto tail, \\y = \lfloor C
  U^{-1/\alpha\_{PL}} \rfloor\\ with \\U\\ uniform and threshold \\C =
  50\\, so every EV-state observation is at least 50.

- `g` has no effect in any component.

The expected EV share is 4.5%. Realised in this draw: 53 observations
(5.3%) are in the EV state and 255 (25.5%) in the zero state; 54
observations are at or above \\C = 50\\, and 37.3% of `y` are 0.

Two intercepts were tuned from their starting values: the EV state's (-3
to -3.1), for an EV share of about 5%, and the Pareto shape's (0.3 to
0.9), so that the tail is heavy but the negative binomial and ZINB
competitors of [`compare_models()`](compare_models.md) still fit: at 0.3
the largest count was 24,914 and
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) failed on
the full data. The default fit on `y ~ x1 + x2 + x3` recovers \\C\_{EV}
= 50\\.

## Reproducing the data


    evinf_bench_data(1000, seed = 1, model = "evzinb", scenario = "example")

returns a tibble [`identical()`](https://rdrr.io/r/base/identical.html)
to `sim_evzinb`; `latent = TRUE` adds each observation's true state.

## See also

[`sim_evinb`](sim_evinb.md), the same process without the zero state;
[`evinf_bench_data`](evinf_bench_data.md).

## Examples

``` r
summary(sim_evzinb)
#>        y                  x1                 x2                 x3       
#>  Min.   :   0.000   Min.   :-3.00805   Min.   :-3.25322   Min.   :0.000  
#>  1st Qu.:   0.000   1st Qu.:-0.69737   1st Qu.:-0.68967   1st Qu.:0.000  
#>  Median :   2.000   Median :-0.03532   Median :-0.03448   Median :1.000  
#>  Mean   :   9.866   Mean   :-0.01165   Mean   :-0.01626   Mean   :0.502  
#>  3rd Qu.:   5.000   3rd Qu.: 0.68843   3rd Qu.: 0.73734   3rd Qu.:1.000  
#>  Max.   :1511.000   Max.   : 3.81028   Max.   : 3.63957   Max.   :1.000  
#>  g          exposure     
#>  a:344   Min.   :0.1570  
#>  b:307   1st Qu.:0.7199  
#>  c:349   Median :0.9983  
#>          Mean   :1.1194  
#>          3rd Qu.:1.3784  
#>          Max.   :4.0206  
# \donttest{
m <- evzinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
            data = sim_evzinb, bootstrap = FALSE)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
coef(m)
#>  count_(Intercept)           count_x1           count_x2           count_x3 
#>          1.0166494          0.5045439         -0.3357213          0.1770077 
#>   zero_(Intercept)            zero_x1            zero_x2            zero_x3 
#>         -1.1884755          0.1013949          0.5498345         -0.1723457 
#>    evi_(Intercept)             evi_x1             evi_x2             evi_x3 
#>         -3.1279647          0.7280104          0.2937412          0.5046237 
#> pareto_(Intercept)          pareto_x1          pareto_x2          pareto_x3 
#>          1.0136432         -0.2519315          0.4114309         -0.2369054 
#>           alpha_nb               c_ev 
#>          0.5690663         50.0000000 
# }
```
