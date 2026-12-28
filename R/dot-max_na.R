#' Maximum without Missing Values
#'
#' @param x Numeric vector.
#'
#' @return The maximum of the non-missing values, or \code{NA} (without a
#'   warning) when there is none.
#'
#' @noRd
.max_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) NA_real_ else max(x)
}
