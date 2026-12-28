#' Survival Probability and CI at a Given Time
#'
#' @param km_df A \code{data.frame} returned by \code{.km_stepfun()} over the
#'   full observation range.
#' @param t Numeric scalar. Time at which S(t) is evaluated.
#' @param t_last Numeric scalar. Last observed time (event or censoring).
#'
#' @return Numeric vector with the estimate and the confidence limits.
#'   \code{NA} when \code{t} is beyond \code{t_last} and the curve has not
#'   reached 0, because S(t) is not estimable there.
#'
#' @noRd
.surv_at <- function(km_df, t, t_last) {
  if (t > t_last && km_df$surv[nrow(km_df)] > 0) return(rep(NA_real_, 3L))
  i <- findInterval(t, km_df$time)
  c(km_df$surv[i], km_df$surv_lo[i], km_df$surv_hi[i])
}
