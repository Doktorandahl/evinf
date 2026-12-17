
#' Out of bag predictive performance of EVZINB and EVINB models
#'
#' @param object A fitted evzinb / evinb model with bootstraps, or an
#'   \code{evzinbcomp} object from \code{\link{compare_models}()}.
#' @param predict_type What type of prediction should be made? Harmonic mean, or exp(log(prediction))?
#' @param metric What metric should be used for the out of bag evaluation? Default options include rmsle, rmse, mse, and mae. Can also take a user supplied function of the form function(y_pred,y_true) which returns a single value
#' @param exclude_degenerate For a single evinf model (or its \code{$model} slot
#'   inside an \code{evzinbcomp}), return \code{NA} for bootstrap replicates
#'   flagged degenerate (default \code{TRUE}) instead of their out-of-bag error,
#'   so positions still line up with the compared models' replicates; see the
#'   \code{alpha_floor} argument of \code{\link{evinf_control}}.
#'
#' @return For a single model, a vector of length \code{n_bootstraps}. For an
#'   \code{evzinbcomp} object, a tibble with one column per compared model
#'   (\code{evinf}, \code{nb}, \code{zinb}, ...) and one row per bootstrap. A
#'   replicate that is \code{NA} in any column (a degenerate evinf replicate,
#'   or a compared model's fit that errored) is \code{NA} in \emph{every}
#'   column, so a column-wise \code{na.rm = TRUE} summary (e.g.
#'   \code{summarize(oob, across(everything(), median, na.rm = TRUE))})
#'   compares the same set of replicates across models rather than silently
#'   different ones; the row mask itself is available as
#'   \code{attr(out, "excluded")} (round8 0.4, review §5).
#' @export
#'
#' @examples
#' \donttest{
#' data(sim_evzinb)
#' # The default C_EV search, c_search = "profile", guards against a local
#' # optimum but takes a second or two here. The ascent, and the tolerance
#' # before round 13j (max.diff.par = 0.01; the default is 1e-3, see
#' # ?evinf_control), keep this example fast.
#' model <- evzinb(y ~ x1 + x2 + x3, data = sim_evzinb, n_bootstraps = 5,
#'                 boot_seed = 1, control = evinf_control(c_search = "ascent",
#'                                                        max.diff.par = 0.01))
#' oob_evaluation(model)
#' }
oob_evaluation <- function(object,predict_type = c('harmonic','explog'),
                           metric = c('rmsle','rmse','mse','mae'),
                           exclude_degenerate = TRUE){
  evinf_require_pareto(object, "oob_evaluation()")  # round14: until round 15

  if (inherits(object, "evzinbcomp")) {
    predict_type <- match.arg(predict_type, c('harmonic', 'explog'))
    metric <- match.arg(metric, c('rmsle', 'rmse', 'mse', 'mae'))
    slots <- setdiff(names(object), c('model', 'evzinb'))
    out <- tibble::tibble(
      evinf = oob_evaluation(object$model, predict_type = predict_type,
                             metric = metric, exclude_degenerate = exclude_degenerate)
    )
    for (s in slots) {
      out[[s]] <- switch(metric,
        rmse = vapply(object[[s]]$bootstraps, function(b)
          if (inherits(b, "try-error") || is.null(b$oob_rmse)) NA_real_ else b$oob_rmse,
          numeric(1)),
        rmsle = vapply(object[[s]]$bootstraps, function(b)
          if (inherits(b, "try-error") || is.null(b$oob_rmsle)) NA_real_ else b$oob_rmsle,
          numeric(1)),
        rep(NA_real_, length(object[[s]]$bootstraps))
      )
    }
    # round8 0.4 (review §5): a degenerate evinf replicate (or a compared
    # model's fit that errored) previously left only that one column NA at
    # the position, so a column-wise na.rm = TRUE summary compared different
    # replicate sets across models. Mask every column at the union of NA
    # positions instead, so the comparison stays paired, and expose the mask
    # so a caller can see which replicates were dropped and why.
    excluded <- Reduce(`|`, lapply(out, is.na))
    if (any(excluded)) {
      out[excluded, ] <- NA_real_
    }
    attr(out, "excluded") <- excluded
    return(out)
  }


  if(is.character(metric)){
    metric <- match.arg(metric, c('rmsle','rmse','mse','mae'))
    ev_metric <- switch(metric,
                        rmsle = rmsle_metric,
                        rmse = rmse_metric,
                        mse = mse_metric,
                        mae = mae_metric)
  }else{
    ev_metric <- metric
  }
  predict_type <- match.arg(predict_type, c('harmonic','explog'))
  
  evals <- purrr::map(object$bootstraps, function(b) {
    if (isTRUE(exclude_degenerate) && !inherits(b, "try-error") && isTRUE(b$degenerate)) {
      return(NA_real_)
    }
    try(oob_inner(b, object$data, predict_type, ev_metric,
                  model_type = class(object)), silent = TRUE)
  })

  evals <- purrr::map(evals, err2na)
  evals <- purrr::reduce(evals, c)

  return(evals)
}


oob_inner <- function(bootstrap,data,predict_type,ev_metric,model_type = c('evzinb','evinb')){
  
  oob_data <- data$data[-bootstrap$boot_id,]
if(model_type=="evzinb"){
  predictions <- predict.evzinb(bootstrap,newdata=oob_data,type=predict_type)
}else{
  predictions <- predict.evinb(bootstrap,newdata=oob_data,type=predict_type)
}
  ev_metric(predictions,data$y[-bootstrap$boot_id])
  
}


err2na <- function(x){
  if(is.null(x) | is(x,'try-error')){
    return(NA)
  }else{
    return(x)
  }
}

# Base-R replacements for the handful of MLmetrics one-liners the package used.
# Signature matches MLmetrics: function(y_pred, y_true).
rmsle_metric <- function(y_pred, y_true) sqrt(mean((log1p(y_pred) - log1p(y_true))^2))
rmse_metric <- function(y_pred, y_true) sqrt(mean((y_pred - y_true)^2))
mse_metric <- function(y_pred, y_true) mean((y_pred - y_true)^2)
mae_metric <- function(y_pred, y_true) mean(abs(y_pred - y_true))


  
