#' Display Label of a Summary Statistic
#'
#' @param statistic Character vector. \code{"median"}, \code{"surv"},
#'   \code{"rmst"}, or \code{"hr"}.
#' @param time Numeric vector. Time of S(t) or truncation time of the RMST.
#'
#' @return Character vector (e.g., \code{"Median"}, \code{"S(12)"},
#'   \code{"RMST(24)"}, \code{"HR"}).
#'
#' @noRd
.stat_label <- function(statistic, time) {
  time_str <- vapply(time, .format_number, character(1))
  name     <- c(median = "Median", surv = "S", rmst = "RMST",
                hr = "HR")[statistic]
  unname(ifelse(is.na(time), name, sprintf("%s(%s)", name, time_str)))
}
