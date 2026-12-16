## Regenerates data/sim_evzinb.rda (round13g A3)
##
## sim_evzinb is the package's example data set for evzinb(): 1000 draws from
## the EVZINB model of evinf_bench_data(scenario = "example"), whose true
## parameters are listed in ?sim_evzinb and returned by
## evinf:::evinf_sim_defaults("example"). They were tuned in round 13g (EV-state
## intercept -3 -> -3.1, Pareto intercept 0.3 unchanged) and are frozen here:
## changing them, or the seed, changes the data set and every example on it.

devtools::load_all(".")

sim_evzinb <- evinf_bench_data(1000, seed = 1, model = "evzinb",
                               scenario = "example")

# The realised figures quoted in ?sim_evzinb.
latent <- evinf_bench_data(1000, seed = 1, model = "evzinb",
                           scenario = "example", latent = TRUE)
stopifnot(identical(latent[names(sim_evzinb)], sim_evzinb))
cat("EV share:", mean(latent$state == "evi"),
    " zero-state share:", mean(latent$state == "zero"),
    " y >= C:", sum(sim_evzinb$y >= 50),
    " zeros:", mean(sim_evzinb$y == 0), "\n")

usethis::use_data(sim_evzinb, overwrite = TRUE, version = 3)
