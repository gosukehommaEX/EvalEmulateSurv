#' Kaplan-Meier Step Function for One Group
#'
#' @description
#' Computes the KM step function with Greenwood variance and a pointwise
#' confidence band (log transformation) from raw vectors without missing
#' values.
#'
#' @param time_vec Numeric vector of observed times.
#' @param event_vec Integer vector of event indicators (1 = event).
#' @param tau_max Numeric scalar. Only event times up to \code{tau_max} are
#'   included.
#' @param z Numeric scalar. Normal quantile for the confidence band.
#'
#' @return A \code{data.frame} with columns \code{time} (0 followed by the
#'   event times), \code{surv} (S(t) from \code{time} up to, but not
#'   including, the time of the next row), \code{var_surv}, \code{surv_lo},
#'   and \code{surv_hi}. The band is \code{NA} where S(t) = 0, because the
#'   log transformation is undefined.
#'
#' @noRd
.km_stepfun <- function(time_vec, event_vec, tau_max, z = qnorm(0.975)) {
  event_times <- sort(unique(time_vec[event_vec == 1L]))
  event_times <- event_times[event_times <= tau_max]

  # If no events, survival stays at 1 throughout
  if (length(event_times) == 0L) {
    return(data.frame(time     = c(0, tau_max),
                      surv     = c(1, 1),
                      var_surv = c(0, 0),
                      surv_lo  = c(1, 1),
                      surv_hi  = c(1, 1)))
  }

  n_total     <- length(time_vec)
  time_sorted <- sort(time_vec)

  surv      <- 1.0
  greenwood <- 0.0
  s_vec     <- numeric(length(event_times))
  v_vec     <- numeric(length(event_times))

  for (i in seq_along(event_times)) {
    tt      <- event_times[i]
    # Number at risk just before tt (observations at tt are still at risk)
    n_risk  <- n_total - findInterval(tt, time_sorted, left.open = TRUE)
    # Number of events at tt
    n_event <- sum(time_vec[event_vec == 1L] == tt)
    surv    <- surv * (1.0 - n_event / n_risk)

    # Greenwood increment: skip when n_risk == n_event (S(t) becomes 0)
    if (n_risk > n_event)
      greenwood <- greenwood + n_event / (n_risk * (n_risk - n_event))

    s_vec[i] <- surv
    v_vec[i] <- surv^2 * greenwood
  }

  # Pointwise CI on the log scale (survival::survfit conf.type = "log")
  s_pos  <- ifelse(s_vec > 0, s_vec, NA_real_)
  se_log <- sqrt(v_vec) / s_pos
  lo_vec <- pmin(exp(log(s_pos) - z * se_log), 1)
  hi_vec <- pmin(exp(log(s_pos) + z * se_log), 1)

  # Include t = 0 with S(0) = 1 as the starting row
  data.frame(
    time     = c(0, event_times),
    surv     = c(1, s_vec),
    var_surv = c(0, v_vec),
    surv_lo  = c(1, lo_vec),
    surv_hi  = c(1, hi_vec)
  )
}
