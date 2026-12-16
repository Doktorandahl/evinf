## Regenerates data/sim_evinb.rda (round13g A3)
##
## sim_evinb is the package's example data set for evinb(): 1000 draws from
## the EVINB model (no zero state) of evinf_bench_data(scenario = "example"), whose true
## parameters are listed in ?sim_evinb and returned by
## evinf:::evinf_sim_defaults("example"). They were tuned in round 13g (EV-state
## intercept -3 -> -3.1, Pareto intercept 0.3 unchanged) and are frozen here:
## changing them, or the seed, changes the data set and every example on it.

devtools::load_all(".")

sim_evinb <- evinf_bench_data(1000, seed = 1, model = "evinb",
                               scenario = "example")

# The realised figures quoted in ?sim_evinb.
latent <- evinf_bench_data(1000, seed = 1, model = "evinb",
                           scenario = "example", latent = TRUE)
stopifnot(identical(latent[names(sim_evinb)], sim_evinb))
cat("EV share:", mean(latent$state == "evi"),
    " y >= C:", sum(sim_evinb$y >= 50),
    " zeros:", mean(sim_evinb$y == 0), "\n")

usethis::use_data(sim_evinb, overwrite = TRUE, version = 3)
