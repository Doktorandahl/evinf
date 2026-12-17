#' Simulated example data from an EVZINB model
#'
#' The package's example data for \code{\link{evzinb}()}: 1,000 draws from an
#' EVZINB model with known true parameters, so a fit can be checked against
#' the truth. The data-generating process lives in code
#' (\code{\link{evinf_bench_data}(scenario = "example")}), and
#' \code{data-raw/sim_evzinb.R} in the package sources reproduces the data set.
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
#' Each observation is in one of three latent states, drawn from a
#' multinomial logit with the count state as the baseline. The coefficients
#' are on the scale \code{coef()} reports.
#'
#' \tabular{lrrrrl}{
#'   Component \tab (Intercept) \tab x1 \tab x2 \tab x3 \tab \cr
#'   Count state, \eqn{\log\mu}{log mu} \tab 1 \tab 0.5 \tab -0.3 \tab 0.2 \tab \eqn{+ \log(exposure)}{+ log(exposure)} \cr
#'   Zero state, log-odds against count \tab -1 \tab 0 \tab 0.5 \tab 0 \tab \cr
#'   EV state, log-odds against count \tab -3.1 \tab 0.6 \tab 0 \tab 0.4 \tab \cr
#'   Pareto shape, \eqn{\log\alpha_{PL}}{log alpha_PL} \tab 0.9 \tab -0.3 \tab 0.2 \tab 0 \tab \cr
#' }
#'
#' \itemize{
#'   \item The count state is negative binomial with mean \eqn{\mu} and
#'     dispersion \eqn{\alpha_{NB} = 0.5} (variance \eqn{\mu + 0.5\mu^2}).
#'   \item The zero state is a structural zero.
#'   \item The EV state is a discretised Pareto tail,
#'     \eqn{y = \lfloor C U^{-1/\alpha_{PL}} \rfloor}{y = floor(C U^(-1/alpha_PL))} with \eqn{U} uniform
#'     and threshold \eqn{C = 50}, so every EV-state observation is at least
#'     50.
#'   \item \code{g} has no effect in any component.
#' }
#'
#' The expected EV share is 4.5\%. Realised in this draw: 53 observations
#' (5.3\%) are in the EV state and 255 (25.5\%) in the zero state; 54
#' observations are at or above \eqn{C = 50}, and 37.3\% of \code{y} are 0.
#'
#' Two intercepts were tuned from their starting values: the EV state's
#' (-3 to -3.1), for an EV share of about 5\%, and the Pareto shape's (0.3 to
#' 0.9), so that the tail is heavy but the negative binomial and ZINB
#' competitors of \code{\link{compare_models}()} still fit: at 0.3 the
#' largest count was 24,914 and \code{MASS::glm.nb()} failed on the full
#' data. The default fit on \code{y ~ x1 + x2 + x3} recovers
#' \eqn{C_{EV} = 50}.
#'
#' @section Reproducing the data:
#' \preformatted{
#' evinf_bench_data(1000, seed = 1, model = "evzinb", scenario = "example")
#' }
#' returns a tibble \code{identical()} to \code{sim_evzinb};
#' \code{latent = TRUE} adds each observation's true state.
#'
#' @seealso \code{\link{sim_evinb}}, the same process without the zero state;
#'   \code{\link{evinf_bench_data}}.
#'
#' @examples
#' summary(sim_evzinb)
#' \donttest{
#' m <- evzinb(y ~ x1 + x2 + x3 + offset(log(exposure)),
#'             data = sim_evzinb, bootstrap = FALSE)
#' coef(m)
#' }
"sim_evzinb"
