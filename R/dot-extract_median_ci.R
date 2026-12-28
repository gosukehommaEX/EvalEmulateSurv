#' Median Survival Time and CI from a KM Step Function
#'
#' @description
#' Finds where the KM curve and its confidence band reach 0.5. When a curve
#' is exactly 0.5 over an interval, the midpoint of the interval is used, the
#' same convention as \code{quantile()} for \code{survival::survfit} objects.
#'
#' @param km_df A \code{data.frame} returned by \code{.km_stepfun()} over the
#'   full observation range.
#' @param t_last Numeric scalar. Last observed time (event or censoring).
#'
#' @return A list with elements \code{median}, \code{ci_lower}, and
#'   \code{ci_upper} (\code{NA} when 0.5 is not reached).
#'
#' @noRd
.extract_median_ci <- function(km_df, t_last) {
  # Tolerance: products such as (1 - 1/6) * (1 - 1/5) * ... can miss 0.5 by a
  # rounding error
  tol <- sqrt(.Machine$double.eps)

  .first_cross <- function(vals, times) {
    reached <- which(vals <= 0.5 + tol)
    if (length(reached) == 0L) return(NA_real_)
    i <- reached[1L]
    if (vals[i] < 0.5 - tol) return(times[i])

    # vals[i] is 0.5: midpoint of the flat segment
    below <- which(vals < 0.5 - tol)
    if (length(below) > 0L) return((times[i] + times[below[1L]]) / 2)
    if (is.na(vals[length(vals)])) return(NA_real_)
    (times[i] + t_last) / 2
  }

  list(
    median   = .first_cross(km_df$surv,    km_df$time),
    ci_lower = .first_cross(km_df$surv_lo, km_df$time),
    ci_upper = .first_cross(km_df$surv_hi, km_df$time)
  )
}
