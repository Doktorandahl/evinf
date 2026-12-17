# Plot the log-likelihood profile over the candidate values of C_EV

Plot the log-likelihood profile over the candidate values of C_EV

## Usage

``` r
plot_c_profile(object)
```

## Arguments

- object:

  A fitted `evzinb` / `evinb` object.

## Value

A `ggplot` object.

## Examples

``` r
# \donttest{
data(sim_evzinb)
# The profile needs no bootstrap replicates.
model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, bootstrap = FALSE)
#> evinf: using a data-driven candidate range for C_EV: [4, 141]. Pass `c.lim` / `control = evinf_control(c.lim = ...)` to override.
plot_c_profile(model)

# }
```
