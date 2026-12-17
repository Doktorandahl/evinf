#' Simulated example data from an EVINB model
#'
#' The package's example data for \code{\link{evinb}()}: 1,000 draws from an
#' EVINB model (a count state and an extreme-value state, no zero state) with
#' known true parameters. It uses the covariates of \code{\link{sim_evzinb}}
#' (the same seed draws the same covariates) and the same count, EV-state
#' and Pareto parameters. The data-generating process lives in code
#' (\code{\link{evinf_bench_data}(model = "evinb", scenario = "example")}),
#' and \code{data-raw/sim_evinb.R} in the package sources reproduces the data
#' set.
#'
#' @format A tibble with 1,000 rows and 6 columns:
#' \describe{
#'   \item{y}{The count outcome.}
#'   \item{x1, x2}{Continuous covariates, standard normal.}
#'   \item{x3}{A binary covariate, Bernoulli(0.5).}
#'   \item{g}{A factor with levels \code{"a"}, \code{"b"}, \code{"c"}, drawn
#'     with equal probability. It has no effect on \code{y}.}
#'   \item{exposure}{A log-normal exposure, \eqn{\log(exposure) \sim
#'     N(0, 0.5^2)}{log(exposure) ~ N(0, 0.5^2)}, entering the count state's mean multiplicatively: fit it
#'     with \code{offset(log(exposure))} in \code{formula_nb}.}
#' }
#'
#' @section Data-generating process:
#' Each observation is in one of two latent states; the EV state has the
#' log-odds below against the count state. The coefficients are on the scale
#' \code{coef()} reports.
#'
#' \tabular{lrrrrl}{
#'   Component \tab (Intercept) \tab x1 \tab x2 \tab x3 \tab \cr
#'   Count state, \eqn{\log\mu}{log mu} \tab 1 \tab 0.5 \tab -0.3 \tab 0.2 \tab \eqn{+ \log(exposure)}{+ log(exposure)} \cr
#'   EV state, log-odds against count \tab -3.1 \tab 0.6 \tab 0 \tab 0.4 \tab \cr
#'   Pareto shape, \eqn{\log\alpha_{PL}}{log alpha_PL} \tab 0.9 \tab -0.3 \tab 0.2 \tab 0 \tab \cr
#' }
#'
#' \itemize{
#'   \item The count state is negative binomial with mean \eqn{\mu} and
#'     dispersion \eqn{\alpha_{NB} = 0.5} (variance \eqn{\mu + 0.5\mu^2}).
#'   \item The EV state is a discretised Pareto tail,
#'     \eqn{y = \lfloor C U^{-1/\alpha_{PL}} \rfloor}{y = floor(C U^(-1/alpha_PL))} with \eqn{U} uniform
#'     and threshold \eqn{C = 50}, so every EV-state observation is at least
#'     50.
#'   \item \code{g} has no effect in any component.
#' }
#'
#' Without a zero state in the denominator of the state probabilities, the
#' same EV-state log-odds give a larger EV share than in
#' \code{sim_evzinb}: 6.1\% expected. Realised in this draw: 63 observations
#' (6.3\%) are in the EV state; 64 observations are at or above \eqn{C = 50},
#' and 17.7\% of \code{y} are 0.
#'
#' @section Reproducing the data:
#' \preformatted{
#' evinf_bench_data(1000, seed = 1, model = "evinb", scenario = "example")
#' }
#' returns a tibble \code{identical()} to \code{sim_evinb};
#' \code{latent = TRUE} adds each observation's true state.
#'
#' @seealso \code{\link{sim_evzinb}}, \code{\link{evinf_bench_data}}.
#'
#' @examples
#' summary(sim_evinb)
#' \donttest{
#' m <- evinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
#'            data = sim_evinb, bootstrap = FALSE)
#' coef(m)
#' }
"sim_evinb"
