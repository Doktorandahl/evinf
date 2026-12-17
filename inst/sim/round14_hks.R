# Round 14 Part D3: the hks specification of ?evzinb under three EV states.
# Not run by the tests.
#
#   (i)   ev = "pareto"
#   (ii)  ev = "gpd", formula_scale = ~ 1
#   (iii) ev = "gpd", formula_scale = the Pareto formula, ~ log1p(troopLag)
#
# Each with the default C_EV search (c_search = "profile") over the default
# range, and B bootstrap replicates on a multisession plan of `workers`.
#
# Usage: Rscript inst/sim/round14_hks.R <B> <workers> <out.rds> [LIB]
#        Rscript inst/sim/round14_hks.R summary <out.rds> [LIB]   (print only)

a <- commandArgs(trailingOnly = TRUE)
summary_only <- identical(a[1], "summary")
if (summary_only) a <- c("0", "1", a[2], a[-(1:2)])
B <- as.integer(a[1])
workers <- as.integer(a[2])
out <- a[3]
if (length(a) >= 4) .libPaths(c(a[4], .libPaths()))
suppressPackageStartupMessages(library(evinf))
data(hks, package = "evinf")
if (!summary_only) future::plan(future::multisession, workers = workers)

f <- osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
  lntpop + brv_AllLag_log + osvAllLagDum + incomp
fp <- ~ log1p(troopLag)
specs <- list(
  pareto = list(family = evinf_family(), formula_scale = NULL),
  gpd1 = list(family = evinf_family(ev = "gpd"), formula_scale = NULL),
  gpdx = list(family = evinf_family(ev = "gpd"), formula_scale = fp)
)

if (summary_only) {
  fits <- readRDS(out)
} else {
fits <- lapply(names(specs), function(nm) {
  s <- specs[[nm]]
  warn <- character(0)
  t_full <- system.time(m0 <- withCallingHandlers(
    suppressMessages(evzinb(f, formula_pareto = fp, formula_scale = s$formula_scale,
                            family = s$family, data = hks, bootstrap = FALSE)),
    warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }
  ))[["elapsed"]]
  t_boot <- system.time(m <- withCallingHandlers(
    suppressMessages(evzinb(f, formula_pareto = fp, formula_scale = s$formula_scale,
                            family = s$family, data = hks, bootstrap = TRUE,
                            n_bootstraps = B, boot_seed = 14)),
    warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }
  ))[["elapsed"]]
  boots <- evinf:::evinf_usable_bootstraps(m, TRUE)
  list(
    name = nm, ll = m$log.lik, npar = length(m$par.all), C = m$coef$C,
    coef_pl = m$coef$Beta.PL, coef_sc = m$coef$Beta.Scale,
    se = sqrt(diag(stats::vcov(m))),
    boot_C = vapply(boots, function(b) b$coef$C, numeric(1)),
    boot_floor = if (!is.null(m$coef$Beta.Scale))
      mean(vapply(boots, function(b) isTRUE(b$kappa_at_floor), logical(1))),
    n_usable = length(boots),
    kappa_range = m$kappa_ratio_range, kappa_at_floor = m$kappa_at_floor,
    kappa_median = if (!is.null(m$coef$Beta.Scale)) {
      ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m))
      stats::median(evinf:::evinf_kappa_ratio(ext, m$coef$Beta.Scale))
    },
    props = colMeans(m$props), resp = m$resp,
    converge = m$converge, warnings = unique(warn),
    time = c(full = t_full, boot = t_boot)
  )
})
names(fits) <- names(specs)
saveRDS(fits, out)
}

cat("\nlog-likelihoods:", vapply(fits, `[[`, numeric(1), "ll"), "\n")
lr <- function(a, b) 2 * (fits[[b]]$ll - fits[[a]]$ll)
cat("LR (ii) vs (i):", lr("pareto", "gpd1"), " df", fits$gpd1$npar - fits$pareto$npar,
    "| (iii) vs (i):", lr("pareto", "gpdx"), " df", fits$gpdx$npar - fits$pareto$npar,
    "| (iii) vs (ii):", lr("gpd1", "gpdx"), "\n")
map <- function(r) max.col(r, ties.method = "first")
cat("MAP changes (i) vs (ii):", mean(map(fits$pareto$resp) != map(fits$gpd1$resp)),
    " (i) vs (iii):", mean(map(fits$pareto$resp) != map(fits$gpdx$resp)), "\n")
for (x in fits) {
  cat("\n--", x$name, "-- C_EV", x$C, " boot C_EV quantiles",
      stats::quantile(x$boot_C, c(0.05, 0.25, 0.5, 0.75, 0.95)), " usable", x$n_usable, "/", B, "\n")
  cat("Beta.PL", round(x$coef_pl, 4), " Beta.Scale",
      if (is.null(x$coef_sc)) "-" else round(x$coef_sc, 4), "\n")
  if (!is.null(x$coef_sc)) {
    cat("kappa/u min/median/max", signif(c(x$kappa_range[1], x$kappa_median, x$kappa_range[2]), 4),
        " at floor", x$kappa_at_floor, " boot floor share", x$boot_floor, "\n")
  }
  cat("mean state probabilities", round(x$props, 4), " converged", x$converge,
      " time full/boot (s)", round(x$time, 1), "\n")
  if (length(x$warnings)) cat("warnings:", substr(x$warnings, 1, 200), sep = "\n  ")
}
