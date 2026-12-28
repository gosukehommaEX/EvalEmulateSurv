#' Validate the Number of Evaluation Points for the RMSE
#'
#' @param n_points Numeric scalar.
#'
#' @return \code{n_points} as an integer.
#'
#' @noRd
.check_n_points <- function(n_points) {
  if (!is.numeric(n_points) || length(n_points) != 1L ||
      !is.finite(n_points) || n_points < 2)
    stop("'n_points' must be a single integer >= 2.", call. = FALSE)
  as.integer(n_points)
}
