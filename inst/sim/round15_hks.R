# Round 15 0.7: round 14's hks comparison (inst/sim/round14_hks.R) re-run with
# round 15's C_EV search (0.2) and kappa ceiling (0.3). Not run by the tests.
#
#   (i)   ev = "pareto"
#   (ii)  ev = "gpd", formula_scale = ~ 1
#   (iii) ev = "gpd", formula_scale = the Pareto formula, ~ log1p(troopLag)
#
# The ?evzinb specification, each with the default C_EV search (c_search =
# "profile") over the default range, and B bootstrap replicates (boot_seed =
# 14) on a multisession plan of `workers`. Each model is also fitted at the
# fixed C_EV values `fixed` (default 195 and 147, round 14's table), for the
# LR statistics at a common C_EV. Runs on a build from before round 15 too
# (the fields round 15 added are then NA), for the before/after table.
#
# Usage: Rscript inst/sim/round15_hks.R <B> <workers> <out.rds> [LIB]
#        Rscript inst/sim/round15_hks.R summary <out.rds> [LIB]   (print only)

a <- commandArgs(trailingOnly = TRUE)
summary_only <- identical(a[1], "summary")
if (summary_only) a <- c("0", "1", a[2], a[-(1:2)])
B <- as.integer(a[1])
workers <- as.integer(a[2])
out <- a[3]
if (length(a) >= 4) .libPaths(c(a[4], .libPaths()))
suppressPackageStartupMessages(library(evinf))
`%||%` <- function(x, y) if (is.null(x)) y else x
data(hks, package = "evinf")
if (!summary_only) future::plan(future::multisession, workers = workers)

f <- osvAll ~ troopLag + policeLag + militaryobserversLag + epduration +
  lntpop + brv_AllLag_log + osvAllLagDum + incomp
fp <- ~ log1p(troopLag)
fixed <- c(195, 147)
specs <- list(
  pareto = list(family = evinf_family(), formula_scale = NULL),
  gpd1 = list(family = evinf_family(ev = "gpd"), formula_scale = NULL),
  gpdx = list(family = evinf_family(ev = "gpd"), formula_scale = fp)
)

fit <- function(s, warn_env, ...) {
  withCallingHandlers(
    suppressMessages(evzinb(f, formula_pareto = fp, formula_scale = s$formula_scale,
                            family = s$family, data = hks, ...)),
    warning = function(w) {
      warn_env$w <- c(warn_env$w, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
}

kappa_ratio <- function(m) {
  if (is.null(m$coef$Beta.Scale)) return(NULL)
  ext <- evinf:::em_extend_design(evinf:::evinf_object_xobj(m))
  evinf:::evinf_kappa_ratio(ext, m$coef$Beta.Scale)
}

if (summary_only) {
  fits <- readRDS(out)
} else {
  fits <- lapply(names(specs), function(nm) {
    s <- specs[[nm]]
    we <- new.env()
    t_full <- system.time(m0 <- fit(s, we, bootstrap = FALSE))[["elapsed"]]
    t_boot <- system.time(m <- fit(s, we, bootstrap = TRUE, n_bootstraps = B,
                                   boot_seed = 14))[["elapsed"]]
    boots <- evinf:::evinf_usable_bootstraps(m, TRUE)
    fb <- failed_bootstraps(m)
    kr <- kappa_ratio(m)
    at_fixed <- lapply(fixed, function(C) {
      mc <- fit(s, we, bootstrap = FALSE,
                control = evinf_control(c.lim = C + c(-1e-6, 1e-6)))
      list(C = C, ll = mc$log.lik, scale = mc$coef$Beta.Scale)
    })
    list(
      name = nm, ll = m$log.lik, ll_full = m0$log.lik, npar = length(m$par.all),
      C = m$coef$C, C_full = m0$coef$C,
      coef_pl = m$coef$Beta.PL, coef_sc = m$coef$Beta.Scale,
      se = sqrt(diag(stats::vcov(m))),
      boot_C = vapply(boots, function(b) b$coef$C, numeric(1)),
      boot_floor = if (!is.null(kr))
        mean(vapply(boots, function(b) isTRUE(b$kappa_at_floor), logical(1))),
      boot_ceiling = if (!is.null(kr))
        mean(vapply(boots, function(b) isTRUE(b$kappa_at_ceiling), logical(1))),
      n_usable = length(boots), failed = as.data.frame(fb),
      kappa = if (!is.null(kr)) c(min = min(kr), median = stats::median(kr), max = max(kr)),
      kappa_at_floor = m$kappa_at_floor, kappa_at_ceiling = m$kappa_at_ceiling %||% NA,
      profile = m$c_profile, profile_pareto = m$c_profile_pareto,
      props = colMeans(m$props), resp = m$resp, at_fixed = at_fixed,
      converge = m$converge, warnings = unique(we$w),
      time = c(full = t_full, boot = t_boot)
    )
  })
  names(fits) <- names(specs)
  saveRDS(fits, out)
}

r3 <- function(x) if (is.null(x)) "-" else paste(formatC(x, format = "f", digits = 4), collapse = ", ")
for (x in fits) {
  cat("\n==", x$name, "==\n")
  cat("log-lik (searched)", sprintf("%.3f", x$ll), " C_EV", x$C,
      "| full-fit run: C_EV", x$C_full, sprintf("%.3f", x$ll_full), "\n")
  cat("bootstrap C_EV 5/25/50/75/95%:", stats::quantile(x$boot_C, c(.05, .25, .5, .75, .95), type = 1),
      " usable", x$n_usable, "\n")
  cat("Beta.PL", r3(x$coef_pl), " Beta.Scale", r3(x$coef_sc), "\n")
  if (!is.null(x$kappa)) {
    cat("kappa / C_EV min/median/max", r3(x$kappa), "\n")
    cat("at floor: full", x$kappa_at_floor, " replicates", x$boot_floor,
        "| at ceiling: full", x$kappa_at_ceiling, " replicates", x$boot_ceiling, "\n")
  }
  cat("mean prior state probabilities", r3(x$props), "\n")
  cat("time: full fit", round(x$time[["full"]], 1), "s, fit + bootstraps", round(x$time[["boot"]], 1), "s\n")
  for (af in x$at_fixed) cat("  at C_EV", af$C, ": log-lik", sprintf("%.3f", af$ll), " scale", r3(af$scale), "\n")
  if (nrow(x$failed)) {
    cat("unusable / non-converged replicates:\n")
    print(table(type = x$failed$type, reason = substr(x$failed$message, 1, 90)))
  }
}
lr <- function(a, b, ll = function(x) x$ll) 2 * (ll(fits[[b]]) - ll(fits[[a]]))
cat("\nLR at the searched C_EV: (ii) vs (i)", round(lr("pareto", "gpd1"), 3),
    " df", fits$gpd1$npar - fits$pareto$npar,
    "| (iii) vs (i)", round(lr("pareto", "gpdx"), 3), " df", fits$gpdx$npar - fits$pareto$npar,
    "| (iii) vs (ii)", round(lr("gpd1", "gpdx"), 3), "\n")
for (k in seq_along(fixed)) {
  llk <- function(x) x$at_fixed[[k]]$ll
  cat("LR at common C_EV", fixed[k], ": (ii) vs (i)", round(lr("pareto", "gpd1", llk), 3),
      "| (iii) vs (i)", round(lr("pareto", "gpdx", llk), 3),
      "| (iii) vs (ii)", round(lr("gpd1", "gpdx", llk), 3), "\n")
}
map <- function(r) max.col(r, ties.method = "first")
cat("MAP changes (i) vs (ii):", mean(map(fits$pareto$resp) != map(fits$gpd1$resp)),
    " (i) vs (iii):", mean(map(fits$pareto$resp) != map(fits$gpdx$resp)), "\n")
