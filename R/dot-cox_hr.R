#' Hazard Ratio between Two Arms and CI
#'
#' @description
#' Cox proportional hazards model with the arm as the only covariate, fitted
#' by \code{survival::coxph()} with the Efron method for ties and a Wald
#' confidence interval.
#'
#' @param time_vec Numeric vector of observed times.
#' @param event_vec Integer vector of event indicators (1 = event).
#' @param is_test Logical vector. \code{TRUE} for the arm in the numerator.
#' @param z Numeric scalar. Normal quantile for the confidence interval.
#'
#' @return Numeric vector with the estimate and the confidence limits.
#'   \code{NA} when the partial likelihood has no finite maximum (e.g., no
#'   event in one arm).
#'
#' @noRd
.cox_hr <- function(time_vec, event_vec, is_test, z) {
  if (sum(event_vec[is_test]) == 0L || sum(event_vec[!is_test]) == 0L)
    return(rep(NA_real_, 3L))

  x   <- as.numeric(is_test)
  # coxph() warns when the estimate diverges
  fit <- tryCatch(
    survival::coxph(survival::Surv(time_vec, event_vec) ~ x, ties = "efron"),
    warning = function(w) NULL
  )
  if (is.null(fit)) return(rep(NA_real_, 3L))

  beta <- unname(fit$coefficients)
  se   <- sqrt(fit$var[1L, 1L])
  exp(c(beta, beta - z * se, beta + z * se))
}
