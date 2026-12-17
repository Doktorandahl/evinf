# Data-driven candidate ranges for C_EV

`evinf_c_lim_default()` is the candidate range for \\C\_{EV}\\ that
[`evzinb()`](evzinb.md) and [`evinb()`](evinb.md) search when
`evinf_control(c.lim = NULL)`, the default. `evinf_c_lim_legacy()` is
the rule used before round 13e, kept so earlier fits can be reproduced.

## Usage

``` r
evinf_c_lim_default(y)

evinf_c_lim_legacy(y)
```

## Arguments

- y:

  The response vector.

## Value

A numeric vector of length 2, the lower and upper end of the range.

## Details

`evinf_c_lim_default()` runs from the median of the positive response
values (the smallest observed value at or above it) up to the largest
observed value below the 10th-largest observation, so at least 10
observations lie above every candidate. It is close to the package's
original behaviour, which searched every unique value. When that range
holds fewer than two observed values (very small or almost constant
data), the legacy rule is used instead.

`evinf_c_lim_legacy()` starts at the 90th percentile of the positive
response values (rounded down to an observed value) and ends at the
third-largest unique value; if fewer than 10 unique positive values lie
in that range, the lower bound drops to the 75th percentile.

## Reproducing fits from before round 13e

Round 13e changed two defaults at once: the \\C\_{EV}\\ search
(`c_search = "profile"` instead of `"ascent"`) and this range. To
reproduce an earlier default fit, restore both:


    y <- model.response(model.frame(y ~ x1 + x2 + x3, sim_evzinb))
    evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
           control = evinf_control(c_search = "ascent",
                                   c.lim = evinf_c_lim_legacy(y)))

`y` must be the response of the rows the model uses, that is, after rows
with a missing value in any model variable are dropped (as
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html) does above).
Bootstrap replicates are reproduced as well, with the same `boot_seed`.

## See also

[`evinf_control()`](evinf_control.md)

## Examples

``` r
data(sim_evzinb)
evinf_c_lim_default(sim_evzinb$y)
#> [1]   4 141
evinf_c_lim_legacy(sim_evzinb$y)
#> [1]  25 262
```
