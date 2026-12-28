#' Validate the Confidence Level
#'
#' @param conf_level Numeric scalar.
#'
#' @return The normal quantile for a two-sided interval.
#'
#' @noRd
.check_conf_level <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("'conf_level' must be a single number in (0, 1).", call. = FALSE)
  qnorm(1 - (1 - conf_level) / 2)
}
