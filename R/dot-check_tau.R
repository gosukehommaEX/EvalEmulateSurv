#' Validate the Truncation Time
#'
#' @param tau Numeric scalar or \code{NULL}.
#' @param t_max_obs Numeric scalar. Maximum observed time across both groups.
#'
#' @return \code{tau}, or \code{t_max_obs} when \code{tau} is \code{NULL}.
#'   A warning is given when \code{tau} exceeds \code{t_max_obs}.
#'
#' @noRd
.check_tau <- function(tau, t_max_obs) {
  if (is.null(tau)) return(t_max_obs)
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0)
    stop("'tau' must be a single positive number.", call. = FALSE)
  if (tau > t_max_obs)
    warning(sprintf(
      "'tau' (%.4f) exceeds the maximum observed time in both groups (%.4f).",
      tau, t_max_obs
    ), call. = FALSE)
  tau
}
