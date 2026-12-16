# Shared fixtures for the test suite.
#
# Fast models use genevzinb2 (100 rows), few bootstraps, no parallelism, and a
# fixed bootstrap seed so results are reproducible. They pin c.lim = c(50, 1000)
# (the pre-0.10.0 default) so structural tests are unaffected by the data-driven
# c.lim default; tests of that default pass their own control. hks tests are
# marked skip_on_cran() in the test file itself.

# Under devtools::test(), pkgload sources this file into the attached
# `package:evinf` environment, so a default formula argument below would
# capture the helper's call frame -- whose parent is `package:evinf`.
# Serialising such a formula (furrr sizes `...`; multisession ships it) then
# warns "'package:evinf' may not be available when loading". Every variable in
# the default formula is a column of `data`, so home it at top level instead.
# (Under R CMD check helpers live in a child of the namespace; no issue there.)
.rehome_default_formula <- function(f) {
  environment(f) <- globalenv()
  f
}

# round13e B1: c_search = "profile" is the package default, but most of the
# suite was written for, and pins its numbers under, the coordinate ascent.
# Tests build their controls with .ascent_control(), which defaults to the
# ascent; a test of the profile search asks for it, and a test of the real
# default calls evinf::evinf_control() or passes no control at all. (Not a
# mask named evinf_control(): under devtools::test() this file is sourced
# into package:evinf, behind the namespace's own evinf_control().)
.ascent_control <- function(..., c_search = "ascent") {
  evinf::evinf_control(..., c_search = c_search)
}

# round13e B2: the pre-13e default control for a formula and data set -- the
# ascent over the legacy data-driven c.lim (see ?evinf_c_lim_legacy).
.legacy_control <- function(formula, data, ...) {
  y <- stats::model.response(stats::model.frame(formula, data))
  .ascent_control(c.lim = evinf::evinf_c_lim_legacy(y), ...)
}

# Pin the pre-0.10.0 defaults (fixed c.lim and init.C) for reproducibility.
.fast_control <- function(...) {
  .ascent_control(c.lim = c(50, 1000), init.C = 200, ...)
}

fit_evzinb_fast <- function(formula_nb = y ~ x1 + x2 + x3,
                            ...,
                            control = .fast_control(),
                            bootstrap = TRUE,
                            n_bootstraps = 5) {
  if (missing(formula_nb)) formula_nb <- .rehome_default_formula(formula_nb)
  data(genevzinb2, package = "evinf", envir = environment())
  suppressMessages(evinf::evzinb(
    formula_nb,
    data = genevzinb2,
    control = control,
    bootstrap = bootstrap,
    n_bootstraps = n_bootstraps,
    multicore = FALSE,
    boot_seed = 123,
    verbose = FALSE,
    ...
  ))
}

fit_evinb_fast <- function(formula_nb = y ~ x1 + x2 + x3,
                           ...,
                           control = .fast_control(),
                           bootstrap = TRUE,
                           n_bootstraps = 5) {
  if (missing(formula_nb)) formula_nb <- .rehome_default_formula(formula_nb)
  data(genevzinb2, package = "evinf", envir = environment())
  suppressMessages(evinf::evinb(
    formula_nb,
    data = genevzinb2,
    control = control,
    bootstrap = bootstrap,
    n_bootstraps = n_bootstraps,
    multicore = FALSE,
    boot_seed = 123,
    verbose = FALSE,
    ...
  ))
}

genevzinb2_factor <- function() {
  data(genevzinb2, package = "evinf", envir = environment())
  set.seed(42)
  genevzinb2$g <- factor(sample(c("a", "b", "c"), nrow(genevzinb2), replace = TRUE))
  genevzinb2
}
