# Simulated data from the EVZINB distribution (superseded)

**Superseded** by [`sim_evzinb`](sim_evzinb.md) and
[`sim_evinb`](sim_evinb.md), which document their true parameters and
are reproducible with [`evinf_bench_data()`](evinf_bench_data.md).
`genevzinb` stays in evinf 1.0.0 and will be removed in 1.1.0.

A simulated dataset of 1,000 observations with one dependent and three
independent variables generated using the EVZINB distribution. Its true
parameters and seed were not recorded.

## Usage

``` r
genevzinb
```

## Format

\## \`genevzinb\` A tibble with 1,000 rows and 4 columns:

- y:

  Dependent variable following the EVZINB distribution

- x1, x2, x3:

  Continuous independent variables following the standard normal
  distribution

## See also

[`sim_evzinb`](sim_evzinb.md)
