# Shift a gpd fit's scale intercept so that its absolute scale is kept as C_EV moves

Returns `par` at `C_to` with the scale intercept shifted by
`log(C_from / C_to)`: every observation's \\\kappa_i = C\_{EV}
\exp(z_i'\delta + o_i)\\ is then what it was at `C_from` (round15 0.2,
D14).

## Usage

``` r
evinf_shift_scale(par, C_from, C_to, x_obj)
```

## Arguments

- par:

  A parameter list with `Beta.Scale`.

- C_from, C_to:

  The C_EV the parameters were fitted at, and the one to move to.

- x_obj:

  The design list (`X.Scale` present), or its extended form from
  [`em_extend_design()`](em_extend_design.md).

## Value

`par` with `C = C_to` and the shifted intercept, or `NULL` when the
scale design has no intercept column.
