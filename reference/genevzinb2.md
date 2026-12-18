# Simulated data from the EVZINB distribution (superseded)

**Superseded** by [`sim_evzinb`](sim_evzinb.md) and
[`sim_evinb`](sim_evinb.md), which document their true parameters and
are reproducible with [`evinf_bench_data()`](evinf_bench_data.md).
`genevzinb2` stays in evinf 1.1.0, the first CRAN release since 0.8.10,
and is removed in 1.2.0 at the earliest. Before 1.0.0 it was the data
set of the package's examples.

A simulated dataset of 100 observations with one dependent and three
independent variables generated using the EVZINB distribution. Its true
parameters and seed were not recorded.

## Usage

``` r
genevzinb2
```

## Format

\## \`genevzinb2\` A tibble with 100 rows and 4 columns:

- y:

  Dependent variable following the EVZINB distribution

- x1, x2, x3:

  Continuous independent variables following the standard normal
  distribution

## See also

[`sim_evzinb`](sim_evzinb.md)
