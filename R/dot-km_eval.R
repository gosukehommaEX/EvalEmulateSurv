#' Evaluate a KM Step Function
#'
#' @param km_df A \code{data.frame} with columns \code{time} (starting at 0)
#'   and \code{surv}, as returned by \code{.km_stepfun()}. Each row gives
#'   S(t) from its \code{time} up to, but not including, the time of the next
#'   row.
#' @param t Numeric vector of non-negative times.
#'
#' @return Numeric vector of survival probabilities. Beyond the last event
#'   time, the last estimate is carried forward.
#'
#' @noRd
.km_eval <- function(km_df, t) {
  km_df$surv[findInterval(t, km_df$time)]
}
