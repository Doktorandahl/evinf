# Round 14 Part D2: simulation study of the generalized Pareto EV state
# (evinf_family(ev = "gpd")). Not run by the tests.
#
# Usage (from a shell; LIB is a library holding the evinf build to study):
#   Rscript inst/sim/round14_gpd_sim.R <part> <reps> <outdir> [c_search] [cores] [LIB]
#
# Parts
#   recovery  data from evinf_bench_data(n, ev = "gpd") at n = 2000 and 10000
#             (delta = (0.5, x2 0.4), Beta.PL = (0.6, x1 0.15)); fits the gpd
#             model (formula_pareto = ~ x1, formula_scale = ~ x2) with
#             bootstraps (100 at n = 2000, 50 at n = 10000), and the
#             ev = "pareto" model on the same data (the misspecification
#             check: how much of the scale leaks into Beta.PL). Records each
#             fit's C_EV profile for the curvature comparison.
#   null      data from evinf_bench_data(2000, ev = "pareto"); fits gpd with
#             formula_scale = ~ 1 and pareto, and records delta_0 and the LR
#             statistic 2 (ll_gpd - ll_pareto).
#
# Every replicate r uses seed r for the data and boot_seed r. Results are
# saved as one .rds per part / n / c_search in <outdir>; summarise with
# Rscript inst/sim/round14_gpd_sim.R summary 0 <outdir>.

a <- commandArgs(trailingOnly = TRUE)
part <- a[1]
reps <- as.integer(a[2])
outdir <- a[3]
c_search <- if (length(a) >= 4) a[4] else "profile"
cores <- if (length(a) >= 5) as.integer(a[5]) else 1L
if (length(a) >= 6) .libPaths(c(a[6], .libPaths()))
suppressPackageStartupMessages(library(evinf))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

gpd <- evinf_family(ev = "gpd")
truth <- c(pl0 = 0.6, pl1 = 0.15, sc0 = 0.5, sc1 = 0.4)

quiet <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(
    suppressMessages(expr),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  attr(val, "warnings") <- w
  val
}

# Percentile and normal intervals from usable bootstrap replicates.
boot_cis <- function(m, names) {
  boots <- evinf:::evinf_usable_bootstraps(m, TRUE)
  b <- do.call(rbind, lapply(boots, function(bb) c(bb$coef$Beta.PL, bb$coef$Beta.Scale)))
  est <- c(m$coef$Beta.PL, m$coef$Beta.Scale)
  if (is.null(b) || nrow(b) < 10) {
    return(list(pct = matrix(NA, length(est), 2), nrm = matrix(NA, length(est), 2), n = 0L))
  }
  pct <- t(apply(b, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE))
  se <- apply(b, 2, stats::sd, na.rm = TRUE)
  nrm <- cbind(est - 1.96 * se, est + 1.96 * se)
  list(pct = pct, nrm = nrm, n = nrow(b))
}

# Second difference of the stored C_EV profile at its argmax, per unit of
# C_EV^2 (candidates are not equally spaced): the curvature of the profile
# log-likelihood there. NA at an endpoint.
profile_curvature <- function(m) {
  p <- m$c_profile
  if (is.null(p)) return(NA_real_)
  p <- p[order(p$c), ]
  p <- p[is.finite(p$loglik), ]
  k <- which.max(p$loglik)
  if (k <= 1 || k >= nrow(p)) return(NA_real_)
  c0 <- p$c[(k - 1):(k + 1)]
  l0 <- p$loglik[(k - 1):(k + 1)]
  2 * (l0[3] * (c0[2] - c0[1]) - l0[2] * (c0[3] - c0[1]) + l0[1] * (c0[3] - c0[2])) /
    ((c0[2] - c0[1]) * (c0[3] - c0[1]) * (c0[3] - c0[2]))
}

one_recovery <- function(r, n, nb) {
  d <- evinf_bench_data(n, seed = r, ev = "gpd")
  ctl <- evinf_control(c_search = c_search)
  t0 <- proc.time()[["elapsed"]]
  m <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, family = gpd,
                    formula_pareto = ~ x1, formula_scale = ~ x2,
                    bootstrap = nb > 0, n_bootstraps = max(nb, 1), boot_seed = r,
                    multicore = FALSE, control = ctl))
  t1 <- proc.time()[["elapsed"]]
  mp <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, formula_pareto = ~ x1,
                     bootstrap = FALSE, control = ctl))
  t2 <- proc.time()[["elapsed"]]
  ci <- if (nb > 0) boot_cis(m, names(truth)) else NULL
  list(r = r, n = n, est = c(m$coef$Beta.PL, m$coef$Beta.Scale),
       C = m$coef$C, ll = m$log.lik, converge = m$converge,
       kappa_at_floor = m$kappa_at_floor, kappa_range = m$kappa_ratio_range,
       ci = ci, curv = profile_curvature(m), n_warn = length(attr(m, "warnings")),
       pareto = list(est = mp$coef$Beta.PL, C = mp$coef$C, ll = mp$log.lik,
                     curv = profile_curvature(mp)),
       time = c(gpd = t1 - t0, pareto = t2 - t1))
}

one_null <- function(r, n) {
  d <- evinf_bench_data(n, seed = r)
  ctl <- evinf_control(c_search = c_search)
  mp <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, formula_pareto = ~ x1,
                     bootstrap = FALSE, control = ctl))
  # At the Pareto fit's C_EV, so the LR compares the two tails only.
  ctl_c <- evinf_control(c_search = c_search, c.lim = mp$coef$C + c(-1e-6, 1e-6))
  mpc <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, formula_pareto = ~ x1,
                      bootstrap = FALSE, control = ctl_c))
  m <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, family = gpd,
                    formula_pareto = ~ x1, bootstrap = FALSE, control = ctl_c))
  list(r = r, delta0 = unname(m$coef$Beta.Scale), C = mp$coef$C,
       lr = 2 * (m$log.lik - mpc$log.lik), converge = m$converge,
       kappa_at_floor = m$kappa_at_floor)
}

run <- function(f, ...) {
  parallel::mclapply(seq_len(reps), function(r) tryCatch(f(r, ...), error = function(e)
    list(r = r, error = conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
}

if (part == "recovery") {
  for (n in c(2000, 10000)) {
    nb <- if (n == 2000) 100L else 50L
    if (identical(Sys.getenv("R14_NO_BOOT"), "1")) nb <- 0L
    res <- run(one_recovery, n = n, nb = nb)
    saveRDS(res, file.path(outdir, sprintf("recovery_n%d_%s.rds", n, c_search)))
    cat("recovery n =", n, "done\n")
  }
} else if (part == "null") {
  res <- run(one_null, n = 2000)
  saveRDS(res, file.path(outdir, sprintf("null_n2000_%s.rds", c_search)))
  cat("null done\n")
} else if (part == "summary") {
  ok <- function(res) Filter(function(x) is.null(x$error), res)
  for (f in list.files(outdir, "^recovery_.*\\.rds$", full.names = TRUE)) {
    res <- ok(readRDS(f))
    est <- do.call(rbind, lapply(res, `[[`, "est"))
    colnames(est) <- names(truth)
    pl <- do.call(rbind, lapply(res, function(x) x$pareto$est))
    cat("\n==", basename(f), ":", length(res), "replicates ==\n")
    tab <- data.frame(truth = truth, mean = colMeans(est), bias = colMeans(est) - truth,
                      mc_se = apply(est, 2, sd) / sqrt(nrow(est)),
                      rmse = sqrt(colMeans(sweep(est, 2, truth)^2)))
    has_ci <- !is.null(res[[1]]$ci)
    if (has_ci) {
      cover <- function(type) rowMeans(sapply(res, function(x) {
        ci <- x$ci[[type]]
        ci[, 1] <= truth & truth <= ci[, 2]
      }), na.rm = TRUE)
      tab$cover_pct <- cover("pct")
      tab$cover_normal <- cover("nrm")
    }
    print(round(tab, 4))
    cat("pareto fit on the same data: Beta.PL mean", round(colMeans(pl), 4),
        " bias", round(colMeans(pl) - truth[1:2], 4), "\n")
    cat("C_EV: gpd", paste(names(table(sapply(res, `[[`, "C"))), table(sapply(res, `[[`, "C")), sep = ":", collapse = " "),
        "| pareto", paste(names(table(sapply(res, function(x) x$pareto$C))), table(sapply(res, function(x) x$pareto$C)), sep = ":", collapse = " "), "\n")
    cat("profile curvature at the argmax, median: gpd", signif(stats::median(sapply(res, `[[`, "curv"), na.rm = TRUE), 3),
        " pareto", signif(stats::median(sapply(res, function(x) x$pareto$curv), na.rm = TRUE), 3), "\n")
    cat("floor share", mean(sapply(res, function(x) isTRUE(x$kappa_at_floor))),
        " converged", mean(sapply(res, function(x) isTRUE(x$converge))),
        " with warnings", mean(sapply(res, `[[`, "n_warn") > 0), "\n")
    tm <- do.call(rbind, lapply(res, `[[`, "time"))
    cat("median time (s): gpd", round(stats::median(tm[, 1]), 2), " pareto", round(stats::median(tm[, 2]), 2), "\n")
  }
  for (f in list.files(outdir, "^null_.*\\.rds$", full.names = TRUE)) {
    res <- ok(readRDS(f))
    lr <- sapply(res, `[[`, "lr")
    d0 <- sapply(res, `[[`, "delta0")
    cat("\n==", basename(f), ":", length(res), "replicates ==\n")
    cat("delta_0: mean", round(mean(d0), 4), " sd", round(sd(d0), 4), " quantiles",
        round(stats::quantile(d0, c(0.05, 0.25, 0.5, 0.75, 0.95)), 3), "\n")
    cat("LR: mean", round(mean(lr), 3), " (chi2_1: 1)  share < 0:", mean(lr < -1e-6),
        " rejection at chi2_1 5%:", mean(lr > stats::qchisq(0.95, 1)), "\n")
    cat("floor share", mean(sapply(res, function(x) isTRUE(x$kappa_at_floor))), "\n")
  }
}
