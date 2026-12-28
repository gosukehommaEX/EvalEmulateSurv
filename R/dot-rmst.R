#' Restricted Mean Survival Time and CI
#'
#' @description
#' The area under the KM curve up to \code{tau}. The variance is the sum over
#' the event times of the squared remaining area times the Greenwood
#' increment, the same formula as the restricted mean of
#' \code{survival::survfit} objects.
#'
#' @param km_df A \code{data.frame} returned by \code{.km_stepfun()} over the
#'   full observation range.
#' @param tau Numeric scalar. Truncation time.
#' @param t_last Numeric scalar. Last observed time (event or censoring).
#' @param z Numeric scalar. Normal quantile for the confidence interval.
#'
#' @return Numeric vector with the estimate and the confidence limits.
#'   \code{NA} when \code{tau} is beyond \code{t_last} and the curve has not
#'   reached 0, because the area is not estimable there.
#'
#' @noRd
.rmst <- function(km_df, tau, t_last, z) {
  if (tau > t_last && km_df$surv[nrow(km_df)] > 0) return(rep(NA_real_, 3L))

  km_df <- km_df[km_df$time < tau, ]
  area  <- km_df$surv * diff(c(km_df$time, tau))
  # Area from each event time to tau
  area_left <- rev(cumsum(rev(area)))
  # Greenwood increments; the area is 0 once S(t) = 0
  cum_green <- ifelse(km_df$surv > 0, km_df$var_surv / km_df$surv^2, NA)
  increment <- diff(c(0, cum_green))
  increment[is.na(increment)] <- 0

  rmst <- sum(area)
  se   <- sqrt(sum(area_left^2 * increment))
  c(rmst, rmst - z * se, rmst + z * se)
}
