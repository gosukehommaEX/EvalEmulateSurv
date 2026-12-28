#' Build the Stratum Label of Each Row for One Specification
#'
#' @description
#' A specification without \code{":"} is a single column name. A
#' specification with \code{":"} is an N-way interaction whose labels are
#' formatted as \code{"v1 / v2 / ..."}.
#'
#' @param data A \code{data.frame}.
#' @param spec Character scalar. \code{"Overall"} or a specification.
#'
#' @return Character vector with one label per row. \code{NA} when any of the
#'   variables is missing.
#'
#' @noRd
.make_strata_col <- function(data, spec) {
  if (spec == "Overall") return(rep("Overall", nrow(data)))

  vars         <- trimws(strsplit(spec, ":", fixed = TRUE)[[1]])
  missing_vars <- vars[!vars %in% names(data)]
  if (length(missing_vars) > 0L)
    stop(sprintf("Variable(s) not found in data: %s",
                 paste(missing_vars, collapse = ", ")), call. = FALSE)

  if (length(vars) == 1L) {
    as.character(data[[vars]])
  } else {
    as.character(interaction(data[, vars, drop = FALSE], sep = " / "))
  }
}
