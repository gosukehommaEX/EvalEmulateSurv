#' RMSE between Two KM Step Functions
#'
#' @param km1,km2 \code{data.frame}s returned by \code{.km_stepfun()} with
#'   event times up to \code{tau}.
#' @param tau Numeric scalar. Right end of the evaluation points.
#' @param n_points Integer. Number of evenly spaced evaluation points.
#'
#' @return Numeric scalar.
#'
#' @noRd
.rmse_value <- function(km1, km2, tau, n_points) {
  t_eval <- seq(0, tau, length.out = n_points)
  sqrt(mean((.km_eval(km1, t_eval) - .km_eval(km2, t_eval))^2))
}
