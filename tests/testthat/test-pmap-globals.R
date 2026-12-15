# round13b: evinf_pmap() must not have furrr scan .x (every bootstrap object)
# for globals, and what it ships to workers must not grow with length(.x).

test_that("evinf_pmap_options() turns furrr's globals scan off and keeps the rest", {
  opts <- evinf:::evinf_pmap_options(seed = 42L, chunk_size = 7L)
  expect_s3_class(opts, "furrr_options")
  expect_false(opts$globals)
  expect_identical(opts$packages, "evinf")
  expect_identical(opts$chunk_size, 7L)
  # furrr stores an integer seed as-is; it derives per-element streams later.
  expect_identical(opts$seed, 42L)
})

# Capture the function evinf_pmap() hands to furrr::future_map() for a call,
# without running it, and return serialised sizes: furrr ships that function
# (and every environment it encloses) to each chunk, so its size is the
# per-chunk cost. Sizes are taken here, before returning, so the captured
# closure can't reach objects that a later call creates in the test's frame.
mapped_fn_sizes <- function(code) {
  captured <- NULL
  testthat::local_mocked_bindings(
    future_map = function(.x, .f, ..., .options) {
      captured <<- .f
      list()
    },
    .package = "furrr"
  )
  force(code)
  inner <- environment(captured)$.f
  list(
    worker = length(serialize(captured, NULL)),
    inner = length(serialize(inner, NULL)),
    worker_env = ls(environment(captured), all.names = TRUE),
    inner_is_ns = identical(environment(inner), asNamespace("evinf"))
  )
}

test_that("evinf_pmap()'s worker does not carry .x with it", {
  sizes_for <- function(n) {
    x <- replicate(n, stats::runif(100), simplify = FALSE)
    mapped_fn_sizes(evinf:::evinf_pmap(x, base::sum, seed = 1L))
  }
  # Warm-up: R's JIT compiles evinf_pmap_worker() after its first call, and
  # closures it makes from then on carry bytecode (~1 KB more), which would
  # otherwise be mistaken for growth with length(.x).
  invisible(sizes_for(1))
  s10 <- sizes_for(10)
  s1000 <- sizes_for(1000)
  expect_lt(abs(s1000$worker - s10$worker), 1024)
  # nothing in the factory's environment but the three things it was given
  expect_setequal(s10$worker_env, c(".f", "p", "label"))
})

test_that("predict()'s per-bootstrap mapped function does not carry the bootstraps", {
  m <- fit_evzinb_fast(n_bootstraps = 2)
  nd <- m$data$data[1:5, ]
  sizes_for <- function(n) {
    boots <- rep(m$bootstraps[1], n)
    mapped_fn_sizes(evinf:::evinf_predict_per_boot(
      boots, newdata = nd, quantile = NULL, want_q = FALSE, evzinb = TRUE,
      multicore = NULL, ncores = NULL, seed = 1L
    ))
  }
  invisible(sizes_for(1))  # JIT warm-up, as above
  s10 <- sizes_for(10)
  s1000 <- sizes_for(1000)
  expect_lt(abs(s1000$worker - s10$worker), 1024)
  expect_lt(abs(s1000$inner - s10$inner), 1024)
  expect_true(s10$inner_is_ns)
})
