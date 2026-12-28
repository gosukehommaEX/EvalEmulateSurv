#' NAUC between Two KM Step Functions
#'
#' @param km1,km2 \code{data.frame}s returned by \code{.km_stepfun()} with
#'   event times up to \code{tau}.
#' @param tau Numeric scalar. Truncation time.
#' @param method_int Character scalar. \code{"exact"} or \code{"right"}.
#'
#' @return Numeric scalar.
#'
#' @noRd
.nauc_value <- function(km1, km2, tau, method_int) {
  breaks <- sort(unique(c(km1$time, km2$time, tau)))
  # Left ends give the exact integral of the right-continuous KM curves
  t_eval <- if (method_int == "exact") breaks[-length(breaks)] else breaks[-1L]
  sum(diff(breaks) * abs(.km_eval(km1, t_eval) - .km_eval(km2, t_eval))) / tau
}
