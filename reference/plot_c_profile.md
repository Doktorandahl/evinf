# Plot the log-likelihood profile over the candidate values of C_EV

For an `evinf_family(ev = "gpd")` fit whose search stored the Pareto
anchor's profile (`c_search = "profile"`, round 15), the Pareto model's
conditional profile is overlaid as a dotted line: the gap between the
two is what the scale \\\kappa\\ buys at each \\C\_{EV}\\.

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
