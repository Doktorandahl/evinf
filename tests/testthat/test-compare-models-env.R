# round13c B: compare_models() builds its competitor formulas in the user's
# formula environment, not in its own frame (which holds `object`, with every
# evinf bootstrap replicate).

ser_size <- function(x) length(serialize(x, NULL))

# What compare_models() hands evinf_pmap() through `...` (in total, and its
# two per-replicate parts: the resample indices and the spec x replicate
# grid), captured by a mock that stops before any refit runs.
compare_models_dots_size <- function(object) {
  size <- NULL
  testthat::local_mocked_bindings(
    evinf_pmap = function(.x, .f, ..., seed, label = "bootstrap",
                          verbose = FALSE, chunk_size = NULL) {
      dots <- list(...)
      size <<- c(total = ser_size(dots), boot_ids = ser_size(dots$boot_ids),
                 grid = ser_size(dots$grid))
      rlang::abort("dots captured", class = "evinf_test_dots_captured")
    },
    .package = "evinf"
  )
  try(suppressWarnings(compare_models(object)), silent = TRUE)
  size
}

test_that("compare_models() ships `...` independent of the bootstrap count (round13c B)", {
  m10 <- fit_evzinb_fast(n_bootstraps = 10)
  # 1000 replicates without fitting them: the refits never run (mocked).
  m1000 <- m10
  m1000$bootstraps <- rep(m10$bootstraps, 100)
  names(m1000$bootstraps) <- paste0("bootstrap_", seq_along(m1000$bootstraps))

  s10 <- compare_models_dots_size(m10)
  s1000 <- compare_models_dots_size(m1000)
  expect_true(is.numeric(s10) && is.numeric(s1000))
  # The resample indices and the grid are one entry per replicate by
  # construction; everything else in `...` (the specs) must not grow.
  per_replicate <- (s1000 - s10)[["boot_ids"]] + (s1000 - s10)[["grid"]]
  expect_lt(abs((s1000 - s10)[["total"]] - per_replicate), 10 * 1024)
})

test_that("compare_models()'s competitor fits do not carry the evinf fit (round13c B)", {
  m <- fit_evzinb_fast(n_bootstraps = 4)
  # Same resamples (so identical refits), but a much heavier evinf fit.
  heavy <- m
  heavy$ballast <- stats::runif(1e6)

  family_part <- function(cmp) cmp[setdiff(names(cmp), c("model", "evzinb"))]
  a <- suppressWarnings(compare_models(m))
  b <- suppressWarnings(compare_models(heavy))
  # object.size() does not follow environments; serialize() does, and that is
  # what saveRDS() and a multisession worker pay for.
  expect_lt(abs(ser_size(family_part(b)) - ser_size(family_part(a))), 10 * 1024)
  expect_false(any(vapply(
    list(a$zinb$full_run$terms$full, a$zinb$bootstraps[[1]]$terms$full),
    function(tt) exists("object", envir = environment(tt), inherits = FALSE),
    logical(1))))
})

test_that("compare_models() resolves formula objects where the user's call did (round13c B)", {
  # `sq` exists only in the calling function's frame. (A non-column variable
  # such as `poly(x1, d)` is rejected by evzinb() itself, which selects every
  # all.vars() name from `data`; a function name is not among them.)
  fit_in_fn <- function(p) {
    sq <- function(x) x^p
    data(genevzinb2, package = "evinf", envir = environment())
    m <- suppressMessages(evzinb(
      y ~ sq(x1) + x2, data = genevzinb2, control = .fast_control(),
      n_bootstraps = 3, multicore = FALSE, boot_seed = 123, verbose = FALSE))
    list(cmp = suppressWarnings(compare_models(m)), data = genevzinb2)
  }
  expect_false(exists("sq", envir = globalenv()))
  res <- fit_in_fn(2)
  cmp <- res$cmp

  expect_false(inherits(cmp$nb$full_run, "try-error"))
  expect_false(inherits(cmp$zinb$full_run, "try-error"))
  expect_true("count_sq(x1)" %in% names(coef(cmp$zinb$full_run)))
  ok <- !vapply(cmp$zinb$bootstraps, inherits, logical(1), "try-error")
  expect_true(all(ok))
  # znb_formula_extractor()'s one-sided formulas must resolve sq() too.
  expect_length(predict(cmp$zinb, newdata = res$data, type = "predicted"), 100L)
})
