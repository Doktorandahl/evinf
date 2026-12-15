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

# --- Identity across plans -----------------------------------------------------
#
# With globals = FALSE everything a worker needs must arrive through .x, `...`
# or the attached evinf namespace. That can only break under a multi-process
# plan -- under sequential everything is in one session whatever the settings
# -- so every evinf_pmap() call site is run under multisession and compared
# with sequential. Verified once, by hand, against main before round13b
# (fitted on the same seeds): every result below was identical there too,
# apart from the wall-clock $time of each replicate.
#
# Excluded from identity, under either plan and on main alike:
# - $time, each replicate's wall-clock fitting time;
# - in compare_models(), the glm.nb / zeroinfl fits' environments (`family`,
#   `terms`, `call`, `formula`): fresh on every run, so never identical().
#   Their values -- coefficients, log-likelihoods, out-of-bag fit -- are
#   compared instead (cm_values()).

drop_time <- function(x) {
  if (is.list(x) && !is.data.frame(x)) {
    x$time <- NULL
    x[] <- lapply(x, drop_time)
  }
  x
}

cm_values <- function(cm) {
  fit_values <- function(f) {
    if (inherits(f, "try-error")) {
      return(f)
    }
    f[intersect(names(f), c("coefficients", "theta", "loglik", "twologlik",
                            "oob_predictions", "oob_rmse", "oob_rmsle",
                            "fit_stats"))]
  }
  lapply(cm[setdiff(names(cm), c("model", "evzinb"))], function(member) {
    list(full = fit_values(member$full_run),
         boots = lapply(member$bootstraps, fit_values))
  })
}

testthat::skip_on_cran()

run_all_pmap_sites <- function() {
  q <- function(x) suppressWarnings(suppressMessages(x))
  # The formula is built in the global environment, as at top level in a
  # user's script. Each replicate keeps the formula, with its environment;
  # under multisession that environment comes back from the worker as a copy,
  # which is never identical() to the live frame a formula built in here
  # would point to.
  f <- stats::as.formula("y ~ x1 + x2 + x3", env = globalenv())
  ctl <- .fast_control()
  data(genevzinb2, package = "evinf", envir = environment())
  fit_z <- q(evinf::evzinb(f, data = genevzinb2, control = ctl,
                           n_bootstraps = 20, boot_seed = 202, verbose = FALSE))
  fit_i <- q(evinf::evinb(f, data = genevzinb2, control = ctl,
                          n_bootstraps = 20, boot_seed = 202, verbose = FALSE))
  starts <- q(evinf::evzinb(
    f, data = genevzinb2,
    control = .fast_control(n_starts = 3), bootstrap = FALSE, start_seed = 5,
    verbose = FALSE
  ))
  list(
    fit_z_boots = drop_time(fit_z$bootstraps),
    fit_i_boots = drop_time(fit_i$bootstraps),
    starts = list(coef = starts$coef, starts = starts$starts),
    pred = q(predict(fit_z, confint = TRUE)),
    pred_q = q(predict(fit_z, type = "quantile", quantile = c(.5, .9),
                       confint = TRUE)),
    pred_ex = q(predict(fit_z, type = "exceedance", threshold = 25,
                        confint = TRUE)),
    me = q(evinf::marginal_effects(fit_z)),
    lr = q(evinf::lr_test(fit_z, "x1", bootstrap = TRUE)),
    ab = drop_time(q(evinf::add_bootstraps(fit_z, 3, boot_seed = 303))$bootstraps),
    cm = cm_values(q(evinf::compare_models(fit_z)))
  )
}

test_that("every evinf_pmap() call site gives identical results under multisession", {
  old <- future::plan(future::sequential)
  withr::defer(future::plan(old))
  seq_res <- run_all_pmap_sites()
  future::plan(future::multisession, workers = 2)
  ms_res <- run_all_pmap_sites()

  for (nm in names(seq_res)) {
    expect_identical(ms_res[[nm]], seq_res[[nm]], label = nm)
  }
  # the multi-start fit really ran three starts in parallel
  expect_identical(nrow(seq_res$starts$starts), 3L)
})

test_that("`...` reaches multisession workers with globals = FALSE", {
  old <- future::plan(future::multisession, workers = 2)
  withr::defer(future::plan(old))
  # a base function with no enclosing frame to fall back on: "a" and
  # sep = "-" can only come from `...`
  res <- evinf:::evinf_pmap(1:6, base::paste, "a", sep = "-", seed = 1L)
  expect_identical(res, lapply(1:6, paste, "a", sep = "-"))
  # worker processes, not the main one, did the work
  pids <- unlist(evinf:::evinf_pmap(1:6, function(i) Sys.getpid(), seed = 1L))
  expect_false(Sys.getpid() %in% pids)
})

test_that("predict(confint = TRUE) under multisession needs no undeclared globals", {
  m <- fit_evzinb_fast(n_bootstraps = 6)
  ref <- suppressWarnings(predict(m, confint = TRUE))
  withr::local_options(future.globals.onReference = "error")
  old <- future::plan(future::multisession, workers = 2)
  withr::defer(future::plan(old))
  expect_identical(suppressWarnings(predict(m, confint = TRUE)), ref)
})
