# Prediction for zinbboot

Prediction for zinbboot

## Usage

``` r
# S3 method for class 'zinbboot'
predict(
  object,
  newdata = NULL,
  type = c("predicted", "counts", "zi", "count_state", "states", "all", "quantile"),
  pred = c("original", "bootstrap_median", "bootstrap_mean"),
  quantile = NULL,
  confint = FALSE,
  conf_level = 0.9,
  ci_type = c("percentile", "basic", "normal", "bc"),
  ...
)
```

## Arguments

- object:

  a fitted zinbboot object

- newdata:

  Data to make predictions on

- type:

  What prediction should be computed? One of `"predicted"`, `"counts"`,
  `"zi"`, `"count_state"`, `"states"`, `"all"` or `"quantile"`. (A
  zero-inflated negative binomial has no extreme-value state, so
  `"evinf"` is not accepted.)

- pred:

  Prediction type, 'original', 'bootstrap_median', or 'bootstrap_mean'

- quantile:

  Quantile for quantile prediction

- confint:

  Should confidence intervals be created?

- conf_level:

  Confidence level when predicting with CIs

- ci_type:

  The bootstrap interval: `"percentile"` (the default), `"basic"`,
  `"normal"` or `"bc"`; see [`confint.evzinb`](confint.evzinb.md). All
  but the percentile are centred on the original fit's prediction.

- ...:

  Not used

## Value

Predictions from zinbboot
