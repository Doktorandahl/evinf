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
