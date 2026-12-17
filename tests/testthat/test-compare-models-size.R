# round13g Part B: what a compare_models() result stores.

.cmp_all <- function(m) {
  suppressMessages(suppressWarnings(compare_models(
    m, poisson_comparison = TRUE, zip_comparison = TRUE,
    hurdle_comparison = TRUE, winsorize = TRUE, razorize = TRUE,
    multicore = FALSE
  )))
}

.competitor_fns <- list(
  nb = quote(MASS::glm.nb), zinb = quote(pscl::zeroinfl),
  poisson = quote(stats::glm), zip = quote(pscl::zeroinfl),
  hurdle = quote(pscl::hurdle)
)

test_that("competitor calls name the function and the data (round13g B1)", {
  m <- fit_evzinb_fast(n_bootstraps = 3)
  cmp <- .cmp_all(m)
  slots <- setdiff(names(cmp), c("model", "evzinb"))
  for (nm in slots) {
    fam <- sub("_(winsor|razor)$", "", nm)
    data_sym <- if (grepl("_winsor$", nm)) quote(data_winsor)
      else if (grepl("_razor$", nm)) quote(data_razor)
      else quote(genevzinb2)
    fits <- c(list(cmp[[nm]]$full_run), cmp[[nm]]$bootstraps)
    for (f in fits[!vapply(fits, inherits, logical(1), "try-error")]) {
      expect_identical(f$call[[1]], .competitor_fns[[fam]], info = nm)
      expect_identical(f$call$data, data_sym, info = nm)
      expect_false(any(vapply(as.list(f$call), is.data.frame, logical(1))), info = nm)
      expect_false(any(vapply(as.list(f$call), is.function, logical(1))), info = nm)
    }
  }
})

test_that("update() refits a competitor (round13g B1)", {
  m <- fit_evzinb_fast(n_bootstraps = 2)
  cmp <- suppressMessages(suppressWarnings(compare_models(
    m, hurdle_comparison = TRUE, winsorize = TRUE, multicore = FALSE)))
  # The user's model was fitted with data = genevzinb2 (fit_evzinb_fast()):
  # update() resolves that name here.
  # glm.nb() puts the fitted theta into its call as init.theta, so its refit
  # starts there and stops within its own tolerance, as for any glm.nb() fit.
  for (nm in c("nb", "zinb", "hurdle")) {
    full <- cmp[[nm]]$full_run
    expect_equal(coef(suppressWarnings(update(full))), coef(full),
                 tolerance = 1e-4, info = nm)
  }
  # A changed formula, as update() is used.
  nb_x1 <- suppressWarnings(update(cmp$nb$full_run, . ~ . - x3))
  expect_identical(names(coef(nb_x1)), c("(Intercept)", "x1", "x2"))
  # A replicate's call names the full data: update() refits on all of it.
  expect_equal(coef(suppressWarnings(update(cmp$zinb$bootstraps[[1]]))),
               coef(cmp$zinb$full_run))
  # Winsorised: the call names data_winsor; pass the stored data.
  w <- cmp$nb_winsor
  expect_equal(coef(suppressWarnings(update(w$full_run, data = w$data))),
               coef(w$full_run), tolerance = 1e-4)
})

test_that("competitor terms live in the formula's environment (round13g B2)", {
  m <- fit_evzinb_fast(n_bootstraps = 2)
  cmp <- .cmp_all(m)
  fenv <- environment(m$formulas$formula_nb)
  for (nm in setdiff(names(cmp), c("model", "evzinb"))) {
    fits <- c(list(cmp[[nm]]$full_run), cmp[[nm]]$bootstraps)
    for (f in fits[!vapply(fits, inherits, logical(1), "try-error")]) {
      tt <- if (inherits(f$terms, "terms")) list(f$terms) else f$terms
      for (t in tt) expect_identical(environment(t), fenv, info = nm)
    }
  }
  # predict() and model.matrix() still work on them.
  nd <- genevzinb2[1:5, ]
  expect_length(predict(cmp$zinb$full_run, newdata = nd), 5L)
  expect_length(predict(cmp$hurdle$bootstraps[[1]], newdata = nd), 5L)
  expect_identical(nrow(model.matrix(cmp$zinb$full_run, model = "count")), 100L)
  expect_identical(nrow(model.matrix(cmp$nb$full_run)), 100L)
})

test_that("the evzinb alias is not stored but still returned (round13g B3)", {
  m <- fit_evzinb_fast(n_bootstraps = 2)
  cmp <- suppressMessages(suppressWarnings(compare_models(m, multicore = FALSE)))
  expect_false("evzinb" %in% names(cmp))
  expect_identical(cmp$evzinb, cmp$model)
  expect_identical(cmp[["evzinb"]], cmp$model)
  # A result saved before round 13g holds its own copy.
  old <- unclass(cmp)
  old$evzinb <- "stored alias"
  class(old) <- "evzinbcomp"
  expect_identical(old$evzinb, "stored alias")
})

test_that("a competitor replicate stores coefficients and indices, not model frames (round13g B4)", {
  m <- fit_evzinb_fast(n_bootstraps = 6)
  cmp <- .cmp_all(m)
  for (nm in setdiff(names(cmp), c("model", "evzinb"))) {
    reps <- unclass(cmp)[[nm]]$bootstraps
    reps <- reps[!vapply(reps, inherits, logical(1), "try-error")]
    expect_gt(length(reps), 0L)
    kb <- vapply(reps, function(r) length(serialize(r, NULL)) / 1024, numeric(1))
    expect_lt(max(kb), 50, label = paste0(nm, " replicate size (KB)"))
  }
  # Twice the replicates, twice the replicates' size: nothing per replicate
  # beyond the replicates themselves.
  m12 <- fit_evzinb_fast(n_bootstraps = 12)
  cmp12 <- .cmp_all(m12)
  size <- function(x) {
    comp <- unclass(x)
    comp$model <- NULL
    length(serialize(comp, NULL)) / 1024
  }
  per_rep <- (size(cmp12) - size(cmp)) / (6 * (length(cmp) - 1L))
  expect_lt(per_rep, 50)
})
