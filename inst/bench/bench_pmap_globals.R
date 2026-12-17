# Benchmark: how much of a bootstrap-parallel predict() is furrr's globals scan?
# (round13b A1). Not run by the tests.
#
# Usage, from a shell:
#   Rscript inst/bench/bench_pmap_globals.R [n_bootstraps] [lib]
#
# `lib` (optional) is a library path to load evinf from, so one script can
# time two installed versions side by side (e.g. main vs a branch). The
# fitted model is cached in tempdir() per n_bootstraps, so repeated runs only
# pay for the fit once per R session's tempdir -- pass a path in
# EVINF_BENCH_CACHE to keep it across runs.
#
# For each plan (sequential, multisession with 2 workers) and each call
# (predict(confint = TRUE), predict(type = "quantile", quantile = 0.9,
# confint = TRUE)) it
# reports wall time, and, from an Rprof() of the main process, the share of
# samples whose call stack includes future's / globals' global-scanning
# functions. The scan runs in the main process, so it shows up here under
# both plans; the computation under multisession runs in the workers and
# appears in the main process only as time waiting on futures.

args <- commandArgs(trailingOnly = TRUE)
n_boot <- if (length(args) >= 1L) as.integer(args[[1]]) else 1000L
lib <- if (length(args) >= 2L) args[[2]] else NULL

library(evinf, lib.loc = lib)
cat("evinf", as.character(utils::packageVersion("evinf", lib.loc = lib)),
    "from", dirname(find.package("evinf")), "\n")
cat("furrr", as.character(utils::packageVersion("furrr")),
    "/ future", as.character(utils::packageVersion("future")),
    "/ globals", as.character(utils::packageVersion("globals")), "\n")

# round13h C3: sim_evzinb, not genevzinb2 (removed in 1.1.0).
data(sim_evzinb, package = "evinf", envir = environment())

cache <- Sys.getenv(
  "EVINF_BENCH_CACHE",
  file.path(tempdir(), sprintf("bench_pmap_globals_fit_%d.rds", n_boot))
)
if (file.exists(cache)) {
  fit <- readRDS(cache)
} else {
  # Fit in parallel so the 1000-replicate fit does not dominate the run; the
  # fit itself is not what is being measured.
  future::plan(future::multisession,
               workers = max(1L, parallelly::availableCores() - 1L))
  t_fit <- system.time(fit <- suppressWarnings(suppressMessages(evinf::evzinb(
    y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = n_boot,
    boot_seed = 1, verbose = FALSE
  ))))
  future::plan(future::sequential)
  cat(sprintf("fit with %d bootstraps: %.1f s\n", n_boot, t_fit[["elapsed"]]))
  saveRDS(fit, cache)
}
cat(sprintf("bootstraps: %d; serialised size of $bootstraps: %.1f MB\n",
            length(fit$bootstraps),
            length(serialize(fit$bootstraps, NULL)) / 1024^2))

nd <- sim_evzinb[1:20, ]
calls <- list(
  predict_confint = function() {
    stats::predict(fit, newdata = nd, confint = TRUE)
  },
  predict_quantile = function() {
    stats::predict(fit, newdata = nd, type = "quantile", quantile = 0.9,
                   confint = TRUE)
  }
)

scan_fns <- c("getGlobalsAndPackages", "globalsOf", "findGlobals",
              "globalsByName", "cleanup.Globals", "packagesOf")

profile_one <- function(f) {
  prof <- tempfile(fileext = ".out")
  on.exit(unlink(prof), add = TRUE)
  utils::Rprof(prof, interval = 0.01)
  t <- system.time(res <- suppressWarnings(suppressMessages(f())))
  utils::Rprof(NULL)
  stacks <- readLines(prof)[-1]
  stacks <- stacks[!grepl("^sample.interval", stacks)]
  in_scan <- vapply(stacks, function(s) {
    any(vapply(scan_fns, function(fn) grepl(paste0('"', fn, '"'), s, fixed = TRUE),
               logical(1)))
  }, logical(1))
  share <- if (length(stacks)) mean(in_scan) else NA_real_
  list(elapsed = t[["elapsed"]], scan_share = share,
       scan_secs = share * t[["elapsed"]], result = res)
}

plans <- list(
  sequential = function() future::plan(future::sequential),
  multisession2 = function() future::plan(future::multisession, workers = 2)
)

rows <- list()
results <- list()
for (pn in names(plans)) {
  plans[[pn]]()
  # Warm the workers so their start-up is not billed to the first call.
  invisible(future::value(future::future(NULL)))
  for (cn in names(calls)) {
    r <- profile_one(calls[[cn]])
    results[[paste(pn, cn)]] <- r$result
    rows[[length(rows) + 1L]] <- data.frame(
      plan = pn, call = cn, elapsed_s = round(r$elapsed, 2),
      scan_share = round(r$scan_share, 3), scan_s = round(r$scan_secs, 2)
    )
  }
}
future::plan(future::sequential)

tab <- do.call(rbind, rows)
print(tab, row.names = FALSE)
for (cn in names(calls)) {
  cat(cn, ": sequential vs multisession identical: ",
      identical(results[[paste("sequential", cn)]],
                results[[paste("multisession2", cn)]]), "\n", sep = "")
}

out <- Sys.getenv("EVINF_BENCH_OUT")
if (nzchar(out)) {
  saveRDS(list(table = tab, results = results), out)
}
