# Package index

## Fitting

Estimate the EVZINB / EVINB model and tune the EM algorithm.

- [`evzinb()`](evzinb.md) : Running an extreme value and zero inflated
  negative binomial model with bootstrapping
- [`evinb()`](evinb.md) : Running an extreme value inflated negative
  binomial model with bootstrapping
- [`evinf_control()`](evinf_control.md) : Control settings for evzinb()
  / evinb()
- [`evinf_c_lim_default()`](evinf_c_lim_default.md)
  [`evinf_c_lim_legacy()`](evinf_c_lim_default.md) : Data-driven
  candidate ranges for C_EV
- [`evinf_family()`](evinf_family.md) : Model family for evzinb() /
  evinb() (round9 E.0)
- [`add_bootstraps()`](add_bootstraps.md) : Add more bootstrap
  replicates to a fitted model
- [`failed_bootstraps()`](failed_bootstraps.md) : Inspect the bootstrap
  replicates that failed or came out degenerate
- [`check_evinf()`](check_evinf.md) : Diagnostic report for a fitted
  evzinb / evinb model

## Summaries and tables

Inspect a fitted model and build regression tables.

- [`summary(`*`<evzinb>`*`)`](summary.evzinb.md) : EVZINB summary
  function

- [`print(`*`<evzinb>`*`)`](print.evzinb.md) : EVZINB print function

- [`tidy(`*`<evzinb>`*`)`](tidy.evzinb.md) : EVZINB tidy function

- [`glance(`*`<evzinb>`*`)`](glance.evzinb.md) : EVZINB and EVINB glance
  functions

- [`augment(`*`<evzinb>`*`)`](augment.evzinb.md) : Augment data with
  fitted values, residuals and state classification

- [`coefficient_extractor()`](coefficient_extractor.md) : Bootstrap
  coefficient extractor

- [`gof_map_evinf()`](gof_map_evinf.md) :

  Goodness-of-fit map for `modelsummary`

- [`gm_evzinb`](gm_evzinb.md) : A goodness-of-fit gof tibble for GOF
  metrics when using modelsummary

## Prediction and effects

Predicted quantities, prediction grids and marginal effects.

- [`predict(`*`<evzinb>`*`)`](predict.evzinb.md) : Predictions from
  evzinb object
- [`predict_grid()`](predict_grid.md) : Build a prediction grid and
  evaluate a model over it
- [`marginal_effects()`](marginal_effects.md) : Average marginal effects
  for an evzinb / evinb model

## Diagnostics and plots

Threshold diagnostics, state classification and plot methods.

- [`plot(`*`<evzinb>`*`)`](plot.evzinb.md)
  [`plot(`*`<evinb>`*`)`](plot.evzinb.md) : Plots for evzinb / evinb
  models
- [`c_profile()`](c_profile.md) : Log-likelihood profile over the
  candidate values of C_EV
- [`plot_c_profile()`](plot_c_profile.md) : Plot the log-likelihood
  profile over the candidate values of C_EV
- [`classify_states()`](classify_states.md) : Prior and posterior state
  classification
- [`state_table()`](state_table.md) : Cross-tabulate prior vs posterior
  state classification

## Model comparison

Compare against negative-binomial and ZINB alternatives.

- [`compare_models()`](compare_models.md) : Function to compare evzinb
  or evinb models with zinb and nb models
- [`compare_fit()`](compare_fit.md)
  [`plot(`*`<evzinbcomp>`*`)`](compare_fit.md) : Compare the
  extreme-value model against its plainer counterparts
- [`lr_test()`](lr_test.md) : Likelihood ratio test for individual
  variables of evzinb
- [`oob_evaluation()`](oob_evaluation.md) : Out of bag predictive
  performance of EVZINB and EVINB models
- [`tidy(`*`<evzinbcomp>`*`)`](evzinbcomp-tidiers.md)
  [`glance(`*`<evzinbcomp>`*`)`](evzinbcomp-tidiers.md) : Stacked tidy /
  glance for a model comparison

## Standard S3 methods

- [`logLik(`*`<evzinb>`*`)`](evinf-s3-accessors.md)
  [`logLik(`*`<evinb>`*`)`](evinf-s3-accessors.md)
  [`nobs(`*`<evzinb>`*`)`](evinf-s3-accessors.md)
  [`nobs(`*`<evinb>`*`)`](evinf-s3-accessors.md)
  [`model.frame(`*`<evzinb>`*`)`](evinf-s3-accessors.md)
  [`model.frame(`*`<evinb>`*`)`](evinf-s3-accessors.md)
  [`formula(`*`<evzinb>`*`)`](evinf-s3-accessors.md)
  [`formula(`*`<evinb>`*`)`](evinf-s3-accessors.md)
  [`terms(`*`<evzinb>`*`)`](evinf-s3-accessors.md)
  [`terms(`*`<evinb>`*`)`](evinf-s3-accessors.md) : logLik / nobs /
  model.frame / formula / terms for evzinb / evinb models
- [`fitted(`*`<evzinb>`*`)`](evinf-s3-predict.md)
  [`fitted(`*`<evinb>`*`)`](evinf-s3-predict.md)
  [`residuals(`*`<evzinb>`*`)`](evinf-s3-predict.md)
  [`residuals(`*`<evinb>`*`)`](evinf-s3-predict.md)
  [`simulate(`*`<evzinb>`*`)`](evinf-s3-predict.md)
  [`simulate(`*`<evinb>`*`)`](evinf-s3-predict.md) : Fitted values,
  residuals and simulations from an evzinb / evinb model
- [`coef(`*`<evzinb>`*`)`](coef.evzinb.md)
  [`coef(`*`<evinb>`*`)`](coef.evzinb.md) : Coefficients of an evzinb /
  evinb model
- [`vcov(`*`<evzinb>`*`)`](vcov.evzinb.md)
  [`vcov(`*`<evinb>`*`)`](vcov.evzinb.md) : Bootstrap covariance matrix
  of an evzinb / evinb model
- [`confint(`*`<evzinb>`*`)`](confint.evzinb.md)
  [`confint(`*`<evinb>`*`)`](confint.evzinb.md) : Confidence intervals
  for an evzinb / evinb model
- [`update(`*`<evzinb>`*`)`](update.evzinb.md)
  [`update(`*`<evinb>`*`)`](update.evzinb.md) : Update and re-fit an
  evzinb / evinb model
- [`reexports`](reexports.md) [`tidy`](reexports.md)
  [`glance`](reexports.md) [`augment`](reexports.md) : Objects exported
  from other packages

## Simulation

- [`revzinb_fit()`](revzinb_fit.md) : Random draws from a fitted evzinb
  model
- [`revinb_fit()`](revinb_fit.md) : Random draws from a fitted evinb
  model

## Data

- [`sim_evzinb`](sim_evzinb.md) : Simulated example data from an EVZINB
  model
- [`sim_evinb`](sim_evinb.md) : Simulated example data from an EVINB
  model
- [`hks`](hks.md) : Replication data for Hultman, Kathman, and
  Shannon (2013) United Nations Peacekeeping and Civilian Protection in
  Civil War
- [`evinf_bench_data()`](evinf_bench_data.md) : Simulate data from an
  EVZINB or EVINB model with known true parameters

## Superseded

Kept in 1.0.0 and removed in 1.1.0; use sim_evzinb / sim_evinb.

- [`genevzinb`](genevzinb.md) : Simulated data from the EVZINB
  distribution (superseded)
- [`genevzinb2`](genevzinb2.md) : Simulated data from the EVZINB
  distribution (superseded)

## Estimation internals

The EM / ECME driver behind evzinb() and evinb(). Not exported;
documented for readers of the algorithm.

- [`em_fit()`](em_fit.md) : EM / ECME driver for the EVZINB and EVINB
  models
- [`em_fit_fixed_c()`](em_fit_fixed_c.md) : EM iterations for the EVZINB
  / EVINB mixture at a fixed \\C\_{EV}\\
- [`em_step()`](em_step.md) : One EM step for the EVZINB / EVINB mixture
  at fixed \\C\_{EV}\\
- [`em_profile_c()`](em_profile_c.md) : Profile the log-likelihood over
  the extreme-value threshold
- [`em_c_candidates()`](em_c_candidates.md) : Candidate set for the
  extreme-value threshold \\C\_{EV}\\
- [`em_extend_design()`](em_extend_design.md) : Prepend the intercept
  column to each component design matrix
- [`em_fitted_values()`](em_fitted_values.md) : Fitted quantities from a
  fitted EVZINB / EVINB parameter set
