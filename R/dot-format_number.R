#' Format a Number without Trailing Zeros
#'
#' @param x Numeric scalar.
#' @param digits Integer. Maximum number of decimal places.
#'
#' @return Character scalar (e.g., \code{"36"}, \code{"36.5"}, \code{"97.5"}).
#'
#' @noRd
.format_number <- function(x, digits = 2L) {
  format(round(x, digits), scientific = FALSE, trim = TRUE)
}
