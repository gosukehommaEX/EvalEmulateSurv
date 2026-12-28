#' K-S Distance between Two KM Step Functions
#'
#' @description
#' The time 0 is included because events can occur at time 0.
#'
#' @param km1,km2 \code{data.frame}s returned by \code{.km_stepfun()} with
#'   event times up to the truncation time.
#'
#' @return Named numeric vector with \code{ks} and \code{t_max_gap}, the first
#'   time of the maximum gap (\code{NA} when the curves are identical).
#'
#' @noRd
.ks_value <- function(km1, km2) {
  t_eval   <- sort(unique(c(km1$time, km2$time)))
  abs_diff <- abs(.km_eval(km1, t_eval) - .km_eval(km2, t_eval))
  ks       <- max(abs_diff)
  # Tolerance: gaps that are equal in exact arithmetic can differ by a
  # rounding error, and the first of them is reported
  tol      <- sqrt(.Machine$double.eps)
  c(ks        = ks,
    t_max_gap = if (ks > tol) t_eval[which(abs_diff > ks - tol)[1L]] else NA)
}
