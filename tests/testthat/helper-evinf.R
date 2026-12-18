# Shared fixtures for the test suite.
#
# Fast models use genevzinb2 (100 rows), few bootstraps, no parallelism, and a
# fixed bootstrap seed so results are reproducible. They pin c.lim = c(50, 1000)
# (the pre-0.10.0 default) so structural tests are unaffected by the data-driven
# c.lim default; tests of that default pass their own control. hks tests are
# marked skip_on_cran() in the test file itself.

# round13g A6: genevzinb and genevzinb2 are superseded by sim_evzinb /
# sim_evinb and leave the package in 1.1.0. The tests, and the identity
# fixtures made from them (fixtures/make_baselines.R), use these copies, so
# removing the data sets touches no test. The top-level copies serve the
# tests that name the data without loading it first.
evinf_fixture_data <- function(name) {
  readRDS(test_path("fixtures", paste0(name, ".rds")))
}
genevzinb <- evinf_fixture_data("genevzinb")
genevzinb2 <- evinf_fixture_data("genevzinb2")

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
# round14 0.2: likewise pdf.pl.type = "exact" is the default since 1.0.0.9000,
# and the suite's pinned numbers were made with "approx".
.ascent_control <- function(..., c_search = "ascent", pdf.pl.type = "approx") {
  evinf::evinf_control(..., c_search = c_search, pdf.pl.type = pdf.pl.type)
}

# round13e B2: the pre-13e default control for a formula and data set -- the
# ascent over the legacy data-driven c.lim (see ?evinf_c_lim_legacy).
.legacy_control <- function(formula, data, ...) {
  y <- stats::model.response(stats::model.frame(formula, data))
  # round13j B: and the tolerance before 13j.
  .ascent_control(c.lim = evinf::evinf_c_lim_legacy(y), max.diff.par = 0.01, scaled_every = 0, ...)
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
  genevzinb2 <- evinf_fixture_data("genevzinb2")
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
  genevzinb2 <- evinf_fixture_data("genevzinb2")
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
  genevzinb2 <- evinf_fixture_data("genevzinb2")
  set.seed(42)
  genevzinb2$g <- factor(sample(c("a", "b", "c"), nrow(genevzinb2), replace = TRUE))
  genevzinb2
}

# round13g: simulated data compared with a fixture written on arm64 macOS.
# rnorm() / rlnorm() can differ in the last bit on other platforms (x86 Linux
# and Windows on CI), so there the double columns are compared to 1e-12 and
# everything else (counts, factors, names, classes) exactly.
expect_same_sim <- function(actual, expected) {
  on_ref_platform <- identical(Sys.info()[["sysname"]], "Darwin") &&
    identical(R.version$arch, "aarch64")
  if (on_ref_platform) return(testthat::expect_identical(actual, expected))
  testthat::expect_identical(names(actual), names(expected))
  testthat::expect_identical(class(actual), class(expected))
  for (v in names(expected)) {
    if (is.double(expected[[v]])) {
      testthat::expect_equal(actual[[v]], expected[[v]], tolerance = 1e-12,
                             label = paste0("column ", v))
    } else {
      testthat::expect_identical(actual[[v]], expected[[v]],
                                 label = paste0("column ", v))
    }
  }
}
