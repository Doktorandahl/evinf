# round15b Part B (D20): a note when more than 10% of the usable bootstrap
# replicates of a gpd fit sit at a scale bound.

# A gpd fit with 100 usable replicates (4 fitted, repeated 25 times) of
# which `n_floor` / `n_ceiling` are flagged at the floor / ceiling.
note_fit <- function(n_floor = 0, n_ceiling = 0) {
  m <- note_base()
  b <- rep(m$bootstraps, 25)
  for (i in seq_along(b)) {
    b[[i]]$degenerate <- FALSE
    b[[i]]$kappa_at_floor <- i <= n_floor
    b[[i]]$kappa_at_ceiling <- i > 100 - n_ceiling
  }
  m$bootstraps <- b
  m
}
note_base <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- suppressWarnings(suppressMessages(evzinb(
        .rehome_default_formula(y ~ x1), data = evinf_fixture_data("genevzinb2"),
        family = evinf_family(ev = "gpd"), formula_scale = ~ x2, bootstrap = TRUE,
        n_bootstraps = 4, boot_seed = 1, multicore = FALSE, control = .fast_control()
      )))
    }
    cache
  }
})

# The four places that print the note, each returning the messages it emits.
note_messages <- function(m) {
  msgs <- character(0)
  grab <- function(expr) withCallingHandlers(expr, message = function(cnd) {
    msgs <<- c(msgs, conditionMessage(cnd))
    invokeRestart("muffleMessage")
  })
  grab(confint(m))
  grab(tidy(m, confint = "bootstrapped"))
  grab(predict(m, type = "ev_params", confint = TRUE, multicore = FALSE))
  s <- utils::capture.output(grab(print(summary(m))))
  list(messages = msgs, summary = paste(s, collapse = "\n"))
}

test_that("no note with no replicate at a bound (round15b B1, B2)", {
  r <- note_messages(note_fit())
  expect_false(any(grepl("usable bootstrap replicates sit at", r$messages)))
  expect_false(grepl("usable bootstrap replicates sit at", r$summary))
  expect_null(evinf:::evinf_bound_note(note_fit()))
})

test_that("no note at or just under 10% (round15b B1, B2)", {
  for (k in c(9, 10)) {
    expect_null(evinf:::evinf_bound_note(note_fit(n_ceiling = k)), info = k)
    expect_null(evinf:::evinf_bound_note(note_fit(n_floor = k)), info = k)
  }
  r <- note_messages(note_fit(n_ceiling = 10, n_floor = 9))
  expect_false(any(grepl("sit at", r$messages)))
  expect_false(grepl("sit at kappa", r$summary))
})

test_that("one note per call just over 10%, naming the bound and the share (round15b B1, B2)", {
  r <- note_messages(note_fit(n_ceiling = 11))
  hit <- grepl("usable bootstrap replicates sit at", r$messages)
  # confint(), tidy() and predict(): one message each.
  expect_identical(sum(hit), 3L)
  expect_true(all(grepl("^Note: 11% of the 100 usable bootstrap replicates sit at kappa_ceiling", r$messages[hit])))
  expect_true(all(grepl("scale and shape \\(pareto\\) coefficients are truncated there", r$messages[hit])))
  expect_match(r$summary, "11% of the 100 usable bootstrap replicates sit at")
  expect_match(r$summary, "kappa_ceiling")
  # Both bounds over the threshold: one note naming both.
  n2 <- evinf:::evinf_bound_note(note_fit(n_floor = 12, n_ceiling = 30))
  expect_match(n2, "12% of the 100 usable bootstrap replicates sit at kappa_floor, and 30% of the 100")
  expect_length(n2, 1L)
  # The share is over the usable replicates: degenerate ones do not count.
  m <- note_fit(n_ceiling = 11)
  for (i in 1:50) m$bootstraps[[i]]$degenerate <- TRUE
  expect_match(evinf:::evinf_bound_note(m), "^Note: 22% of the 50 usable")
  expect_match(evinf:::evinf_bound_note(m, exclude_degenerate = FALSE), "^Note: 11% of the 100 usable")
})

test_that("a Pareto fit never prints the note (round15b B1, B2)", {
  p <- fit_evzinb_fast(y ~ x1, n_bootstraps = 4)
  b <- rep(p$bootstraps, 25)
  for (i in seq_along(b)) b[[i]]$kappa_at_ceiling <- TRUE
  p$bootstraps <- b
  expect_null(evinf:::evinf_bound_note(p))
  r <- note_messages(p)
  expect_false(any(grepl("sit at", r$messages)))
  expect_false(grepl("sit at kappa", r$summary))
})
