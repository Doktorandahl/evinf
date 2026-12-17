# Data-driven candidate ranges for C_EV

`evinf_c_lim_default()` is the candidate range for \\C\_{EV}\\ that
[`evzinb()`](evzinb.md) and [`evinb()`](evinb.md) search when
`evinf_control(c.lim = NULL)`, the default. `evinf_c_lim_legacy()` is
the rule used before round 13e. It reproduces that rule's candidate
*range*, not earlier fits bit-for-bit (see below).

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
(`c_search = "profile"` instead of `"ascent"`) and this range. Round 13j
changed the default tolerance `max.diff.par` from 0.01 to 0.001. To come
close to an earlier default fit, restore all three:


    y <- model.response(model.frame(y ~ x1 + x2 + x3, sim_evzinb))
    evzinb(y ~ x1 + x2 + x3, data = sim_evzinb,
           control = evinf_control(c_search = "ascent",
                                   c.lim = evinf_c_lim_legacy(y),
                                   max.diff.par = 0.01))

`y` must be the response of the rows the model uses, that is, after rows
with a missing value in any model variable are dropped (as
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html) does above).

This reproduces the old candidate range and search, not the old fits
bit-for-bit: round 13j also changed the direction of the EM's line
search (when a block's Newton step lowers the log-likelihood, the search
now runs along that whole step rather than its last sub-step), which
moves most fits in their last digits and some, such as an ascent in a
narrow `c.lim`, by more. Bootstrap replicates use the same resamples for
the same `boot_seed`.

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
