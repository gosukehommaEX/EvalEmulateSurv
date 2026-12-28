#' Relative Absolute Error
#'
#' @param x1 Numeric vector. Values of group 1 (reference).
#' @param x2 Numeric vector. Values of group 2.
#'
#' @return Numeric vector |x1 - x2| / |x1|, \code{NA} where a value is missing
#'   or \code{x1} is 0.
#'
#' @noRd
.rae <- function(x1, x2) {
  ifelse(x1 == 0, NA_real_, abs(x1 - x2) / abs(x1))
}
