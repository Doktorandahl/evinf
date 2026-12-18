#' Simulated data from the EVZINB distribution (superseded)
#'
#' @description
#' \strong{Superseded} by \code{\link{sim_evzinb}} and \code{\link{sim_evinb}},
#' which document their true parameters and are reproducible with
#' \code{\link{evinf_bench_data}()}. \code{genevzinb2} stays in evinf 1.1.0, the first CRAN release
#' since 0.8.10, and is removed in 1.2.0 at the earliest. Before 1.0.0 it was the data set of the
#' package's examples.
#'
#' A simulated dataset of 100 observations with one dependent and three
#' independent variables generated using the EVZINB distribution. Its true
#' parameters and seed were not recorded.
#'
#' @format ## `genevzinb2`
#' A tibble with 100 rows and 4 columns:
#' \describe{
#'   \item{y}{Dependent variable following the EVZINB distribution}
#'   \item{x1, x2, x3}{Continuous independent variables following the standard normal distribution}
#' }
#'
#' @seealso \code{\link{sim_evzinb}}
"genevzinb2"
