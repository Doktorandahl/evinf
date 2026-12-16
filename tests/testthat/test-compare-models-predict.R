# Round 13e C1: competitor predict() without newdata on transformed formulas.

test_that("competitor predict() without newdata equals predict() on the fitted data (round13e C1)", {
  data(genevzinb2, package = "evinf", envir = environment())
  make <- function(k) {
    sq <- function(x) x^2
    if (k == 1L) y ~ sq(x1) + x2 else y ~ poly(x1, 2) + x3
  }
  for (k in 1:2) {
    f <- make(k)
    m <- fit_evzinb_fast(f, n_bootstraps = 3)
    comp <- suppressWarnings(suppressMessages(compare_models(
      m, poisson_comparison = TRUE, zip_comparison = TRUE, hurdle_comparison = TRUE
    )))
    two_part <- c("zinb", "zip", "hurdle")
    for (nm in c("nb", "zinb", "poisson", "zip", "hurdle")) {
      obj <- comp[[nm]]
      expect_false(is.null(obj$data), info = nm)
      types <- if (nm %in% two_part) c("predicted", "counts", "zi", "count_state", "all") else
        c("predicted", "all")
      for (ty in types) {
        p0 <- suppressWarnings(predict(obj, type = ty, quantile = if (ty == "all") 0.5))
        p1 <- suppressWarnings(predict(obj, newdata = genevzinb2, type = ty,
                                       quantile = if (ty == "all") 0.5))
        expect_equal(p0, p1, info = paste(nm, ty))
      }
      p0 <- suppressWarnings(predict(obj, type = "quantile", quantile = 0.9))
      p1 <- suppressWarnings(predict(obj, newdata = genevzinb2, type = "quantile", quantile = 0.9))
      expect_equal(p0, p1, info = paste(nm, "quantile"))
      # The bootstrap paths (median prediction, confidence intervals).
      p0 <- suppressWarnings(predict(obj, pred = "bootstrap_median"))
      p1 <- suppressWarnings(predict(obj, newdata = genevzinb2, pred = "bootstrap_median"))
      expect_equal(p0, p1, info = paste(nm, "bootstrap_median"))
      c0 <- suppressWarnings(predict(obj, confint = TRUE))
      c1 <- suppressWarnings(predict(obj, newdata = genevzinb2, confint = TRUE))
      expect_equal(c0, c1, info = paste(nm, "confint"))
    }
    # The predictions use the transformed design: the full-sample count
    # prediction matches pscl's own fitted values.
    expect_equal(as.numeric(predict(comp$zinb)), as.numeric(stats::fitted(comp$zinb$full_run)),
                 tolerance = 1e-8)
  }
})
