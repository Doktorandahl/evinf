# Round 15 0.7: round 14's simulation of the generalized Pareto EV state
# (inst/sim/round14_gpd_sim.R), re-run with round 15's C_EV search (0.2) and
# kappa ceiling (0.3), with the same seeds. Not run by the tests.
#
# Usage (from a shell; LIB is a library holding the evinf build to study):
#   Rscript inst/sim/round15_gpd_sim.R <part> <reps> <outdir> [c_search] [cores] [LIB]
#
# Parts
#   recovery  as round 14: data from evinf_bench_data(n, ev = "gpd") at
#             n = 2000 and 10000 (delta = (0.5, x2 0.4), Beta.PL = (0.6, x1
#             0.15)); the gpd model (formula_pareto = ~ x1, formula_scale =
#             ~ x2) with bootstraps (100 at n = 2000, 50 at n = 10000) under
#             c_search = "profile", none under "ascent"; and the ev = "pareto"
#             model on the same data. Also records whether the fit ended at
#             the kappa ceiling and its stored C_EV profile.
#   null      data from evinf_bench_data(2000, ev = "pareto") (the Pareto
#             model; Beta.PL = (0.6, x1 0.15)). As round 14: gpd ~ 1 and
#             pareto at the Pareto fit's C_EV, and the LR there. Added in
#             round 15: both models searched (each at its own C_EV) with 100
#             bootstraps under "profile", for the bias and the percentile and
#             normal coverage of pareto_(Intercept) under both models and of
#             scale_(Intercept) (truth 0) under gpd ~ 1; the LR at the
#             searched C_EV; and the share of gpd fits at the ceiling.
#
# Every replicate r uses seed r for the data and boot_seed r. Intervals are
# 95% (nominal 0.95), as in round 14's script. Results are saved as one .rds
# per part / n / c_search in <outdir>; summarise with
#   Rscript inst/sim/round15_gpd_sim.R summary 0 <outdir> [round14 outdir]

a <- commandArgs(trailingOnly = TRUE)
part <- a[1]
reps <- as.integer(a[2])
outdir <- a[3]
c_search <- if (length(a) >= 4) a[4] else "profile"
cores <- if (length(a) >= 5) as.integer(a[5]) else 1L
if (part != "summary" && length(a) >= 6) .libPaths(c(a[6], .libPaths()))
suppressPackageStartupMessages(library(evinf))
`%||%` <- function(x, y) if (is.null(x)) y else x
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

gpd <- evinf_family(ev = "gpd")
truth <- c(pl0 = 0.6, pl1 = 0.15, sc0 = 0.5, sc1 = 0.4)
truth_null <- c(pl0 = 0.6, pl1 = 0.15, sc0 = 0)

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

# Percentile and normal 95% intervals from usable bootstrap replicates, for
# c(Beta.PL, Beta.Scale).
boot_cis <- function(m) {
  boots <- evinf:::evinf_usable_bootstraps(m, TRUE)
  b <- do.call(rbind, lapply(boots, function(bb) c(bb$coef$Beta.PL, bb$coef$Beta.Scale)))
  est <- c(m$coef$Beta.PL, m$coef$Beta.Scale)
  ceil <- mean(vapply(boots, function(bb) isTRUE(bb$kappa_at_ceiling), logical(1)))
  if (is.null(b) || nrow(b) < 10) {
    return(list(pct = matrix(NA, length(est), 2), nrm = matrix(NA, length(est), 2),
                n = 0L, ceiling = ceil))
  }
  pct <- t(apply(b, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE))
  se <- apply(b, 2, stats::sd, na.rm = TRUE)
  nrm <- cbind(est - 1.96 * se, est + 1.96 * se)
  list(pct = pct, nrm = nrm, n = nrow(b), ceiling = ceil)
}

# Second difference of the stored C_EV profile at its argmax (round 14).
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

profile_of <- function(m) {
  p <- m$c_profile
  if (is.null(p)) NULL else data.frame(c = p$c, loglik = p$loglik)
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
  ci <- if (nb > 0) boot_cis(m) else NULL
  list(r = r, n = n, est = c(m$coef$Beta.PL, m$coef$Beta.Scale),
       C = m$coef$C, ll = m$log.lik, converge = m$converge,
       kappa_at_floor = m$kappa_at_floor, kappa_at_ceiling = m$kappa_at_ceiling %||% NA,
       kappa_range = m$kappa_ratio_range,
       ci = ci, curv = profile_curvature(m), profile = profile_of(m),
       n_warn = length(attr(m, "warnings")),
       pareto = list(est = mp$coef$Beta.PL, C = mp$coef$C, ll = mp$log.lik,
                     curv = profile_curvature(mp), profile = profile_of(mp)),
       time = c(gpd = t1 - t0, pareto = t2 - t1))
}

one_null <- function(r, n, nb) {
  d <- evinf_bench_data(n, seed = r)
  ctl <- evinf_control(c_search = c_search)
  # Round 14: both models at the Pareto fit's C_EV.
  mp0 <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, formula_pareto = ~ x1,
                      bootstrap = FALSE, control = ctl))
  ctl_c <- evinf_control(c_search = c_search, c.lim = mp0$coef$C + c(-1e-6, 1e-6))
  mpc <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, formula_pareto = ~ x1,
                      bootstrap = FALSE, control = ctl_c))
  mc <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, family = gpd,
                     formula_pareto = ~ x1, bootstrap = FALSE, control = ctl_c))
  out <- list(r = r, delta0 = unname(mc$coef$Beta.Scale), C = mp0$coef$C,
              lr = 2 * (mc$log.lik - mpc$log.lik), converge = mc$converge,
              kappa_at_floor = mc$kappa_at_floor,
              kappa_at_ceiling = mc$kappa_at_ceiling %||% NA)
  # Round 15: both models searched, each at its own C_EV, with bootstraps.
  if (nb > 0) {
    mp <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, formula_pareto = ~ x1,
                       bootstrap = TRUE, n_bootstraps = nb, boot_seed = r,
                       multicore = FALSE, control = ctl))
    m <- quiet(evzinb(y ~ x1 + x2 + x3, data = d, family = gpd, formula_pareto = ~ x1,
                      bootstrap = TRUE, n_bootstraps = nb, boot_seed = r,
                      multicore = FALSE, control = ctl))
    out$searched <- list(
      lr = 2 * (m$log.lik - mp$log.lik), C_gpd = m$coef$C, C_pareto = mp$coef$C,
      est_gpd = c(m$coef$Beta.PL, m$coef$Beta.Scale), est_pareto = mp$coef$Beta.PL,
      ci_gpd = boot_cis(m), ci_pareto = boot_cis(mp),
      kappa_at_ceiling = m$kappa_at_ceiling %||% NA, kappa_at_floor = m$kappa_at_floor,
      profile = profile_of(m)
    )
  }
  out
}

run <- function(f, ...) {
  parallel::mclapply(seq_len(reps), function(r) tryCatch(f(r, ...), error = function(e)
    list(r = r, error = conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
}

if (part == "recovery") {
  for (n in c(2000, 10000)) {
    nb <- if (c_search == "ascent") 0L else if (n == 2000) 100L else 50L
    res <- run(one_recovery, n = n, nb = nb)
    saveRDS(res, file.path(outdir, sprintf("recovery_n%d_%s.rds", n, c_search)))
    cat("recovery n =", n, "done\n")
  }
} else if (part == "null") {
  nb <- if (c_search == "ascent") 0L else 100L
  res <- run(one_null, n = 2000, nb = nb)
  saveRDS(res, file.path(outdir, sprintf("null_n2000_%s.rds", c_search)))
  cat("null done\n")
} else if (part == "summary") {
  ok <- function(res) Filter(function(x) is.null(x$error), res)
  cover <- function(res, type, tr, sel = function(x) x$ci) {
    rowMeans(sapply(res, function(x) {
      ci <- sel(x)[[type]]
      ci[, 1] <= tr & tr <= ci[, 2]
    }), na.rm = TRUE)
  }
  for (f in list.files(outdir, "^recovery_.*\\.rds$", full.names = TRUE)) {
    all <- readRDS(f)
    res <- ok(all)
    est <- do.call(rbind, lapply(res, `[[`, "est"))
    colnames(est) <- names(truth)
    pl <- do.call(rbind, lapply(res, function(x) x$pareto$est))
    cat("\n==", basename(f), ":", length(res), "replicates (", length(all) - length(res), "errors) ==\n")
    tab <- data.frame(truth = truth, mean = colMeans(est),
                      median = apply(est, 2, stats::median),
                      bias = colMeans(est) - truth,
                      mc_se = apply(est, 2, sd) / sqrt(nrow(est)),
                      rmse = sqrt(colMeans(sweep(est, 2, truth)^2)))
    if (!is.null(res[[1]]$ci)) {
      tab$cover_pct <- cover(res, "pct", truth)
      tab$cover_normal <- cover(res, "nrm", truth)
    }
    print(round(tab, 4))
    cat("pareto fit on the same data: Beta.PL mean", round(colMeans(pl), 4),
        " median", round(apply(pl, 2, stats::median), 4),
        " bias", round(colMeans(pl) - truth[1:2], 4), "\n")
    tabC <- function(v) paste(names(table(v)), table(v), sep = ":", collapse = " ")
    cat("C_EV: gpd", tabC(sapply(res, `[[`, "C")), "| pareto",
        tabC(sapply(res, function(x) x$pareto$C)), "\n")
    cat("profile curvature at the argmax, median: gpd",
        signif(stats::median(sapply(res, `[[`, "curv"), na.rm = TRUE), 3),
        " pareto", signif(stats::median(sapply(res, function(x) x$pareto$curv), na.rm = TRUE), 3), "\n")
    cat("floor share", mean(sapply(res, function(x) isTRUE(x$kappa_at_floor))),
        " ceiling share", mean(sapply(res, function(x) isTRUE(x$kappa_at_ceiling))),
        " converged", mean(sapply(res, function(x) isTRUE(x$converge))),
        " with warnings", mean(sapply(res, `[[`, "n_warn") > 0), "\n")
    if (!is.null(res[[1]]$ci)) {
      cat("usable replicates per fit, median", stats::median(sapply(res, function(x) x$ci$n)),
          " min", min(sapply(res, function(x) x$ci$n)),
          "; replicates at the ceiling, mean share", round(mean(sapply(res, function(x) x$ci$ceiling %||% NA), na.rm = TRUE), 4), "\n")
    }
    cat("gpd log-lik below pareto's:", sum(sapply(res, function(x) x$ll < x$pareto$ll - 1e-8)), "\n")
    tm <- do.call(rbind, lapply(res, `[[`, "time"))
    cat("median time (s): gpd", round(stats::median(tm[, 1]), 2), " pareto", round(stats::median(tm[, 2]), 2), "\n")
  }
  for (f in list.files(outdir, "^null_.*\\.rds$", full.names = TRUE)) {
    all <- readRDS(f)
    res <- ok(all)
    cat("\n==", basename(f), ":", length(res), "replicates (", length(all) - length(res), "errors) ==\n")
    lr_report <- function(lr, ceil, label) {
      q <- stats::quantile(lr, c(0.5, 0.9, 0.95, 0.99))
      cat(sprintf("%s: n %d  mean %.3f  share < 0 %.3f  reject 5%% %.3f  1%% %.3f  q50/90/95/99 %s\n",
                  label, length(lr), mean(lr), mean(lr < -1e-6),
                  mean(lr > stats::qchisq(0.95, 1)), mean(lr > stats::qchisq(0.99, 1)),
                  paste(round(q, 2), collapse = " / ")))
      keep <- !ceil
      cat(sprintf("%s without fits at the ceiling: n %d  reject 5%% %.3f  1%% %.3f  q90/95/99 %s\n",
                  label, sum(keep), mean(lr[keep] > stats::qchisq(0.95, 1)),
                  mean(lr[keep] > stats::qchisq(0.99, 1)),
                  paste(round(stats::quantile(lr[keep], c(0.9, 0.95, 0.99)), 2), collapse = " / ")))
    }
    lr <- sapply(res, `[[`, "lr")
    d0 <- sapply(res, `[[`, "delta0")
    ceil <- sapply(res, function(x) isTRUE(x$kappa_at_ceiling))
    cat("chi2_1 reference: q50/90/95/99", paste(round(stats::qchisq(c(0.5, 0.9, 0.95, 0.99), 1), 2), collapse = " / "), "\n")
    cat("delta_0 (at the Pareto C_EV): mean", round(mean(d0), 4), " sd", round(sd(d0), 4), " quantiles 5/25/50/75/95",
        round(stats::quantile(d0, c(0.05, 0.25, 0.5, 0.75, 0.95)), 3), "\n")
    lr_report(lr, ceil, "LR at the Pareto fit's C_EV")
    cat("floor share", mean(sapply(res, function(x) isTRUE(x$kappa_at_floor))),
        " ceiling share", mean(ceil), "\n")
    s <- Filter(function(x) !is.null(x$searched), res)
    if (length(s)) {
      ss <- lapply(s, `[[`, "searched")
      lr_s <- sapply(ss, `[[`, "lr")
      ceil_s <- sapply(ss, function(x) isTRUE(x$kappa_at_ceiling))
      lr_report(lr_s, ceil_s, "LR at each model's searched C_EV")
      cat("searched gpd: ceiling share", mean(ceil_s), " floor share",
          mean(sapply(ss, function(x) isTRUE(x$kappa_at_floor))),
          " C_EV differs from pareto's", mean(sapply(ss, function(x) x$C_gpd != x$C_pareto)), "\n")
      eg <- do.call(rbind, lapply(ss, `[[`, "est_gpd"))
      ep <- do.call(rbind, lapply(ss, `[[`, "est_pareto"))
      tab <- data.frame(
        fit = c("gpd ~ 1", "gpd ~ 1", "gpd ~ 1", "pareto", "pareto"),
        term = c("pareto_(Intercept)", "pareto_x1", "scale_(Intercept)", "pareto_(Intercept)", "pareto_x1"),
        truth = c(truth_null, truth_null[1:2]),
        mean = c(colMeans(eg), colMeans(ep)),
        median = c(apply(eg, 2, stats::median), apply(ep, 2, stats::median)),
        bias = c(colMeans(eg) - truth_null, colMeans(ep) - truth_null[1:2]),
        mc_se = c(apply(eg, 2, sd), apply(ep, 2, sd)) / sqrt(length(ss)),
        cover_pct = c(cover(ss, "pct", truth_null, function(x) x$ci_gpd),
                      cover(ss, "pct", truth_null[1:2], function(x) x$ci_pareto)),
        cover_normal = c(cover(ss, "nrm", truth_null, function(x) x$ci_gpd),
                         cover(ss, "nrm", truth_null[1:2], function(x) x$ci_pareto))
      )
      tab[, -(1:2)] <- round(tab[, -(1:2)], 4)
      print(tab, row.names = FALSE)
      cat("usable replicates per fit, median: gpd", stats::median(sapply(ss, function(x) x$ci_gpd$n)),
          " pareto", stats::median(sapply(ss, function(x) x$ci_pareto$n)),
          "; gpd replicates at the ceiling, mean share",
          round(mean(sapply(ss, function(x) x$ci_gpd$ceiling %||% NA), na.rm = TRUE), 4), "\n")
    }
  }
}
