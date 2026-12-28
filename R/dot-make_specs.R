#' Build the List of Subgroup Specifications
#'
#' @param subgroup_var Character vector or \code{NULL}.
#' @param include_overall Logical scalar. Ignored when \code{subgroup_var} is
#'   \code{NULL}.
#'
#' @return Character vector of unique specifications, with \code{"Overall"}
#'   for the overall population.
#'
#' @noRd
.make_specs <- function(subgroup_var, include_overall = FALSE) {
  if (!is.logical(include_overall) || length(include_overall) != 1L ||
      is.na(include_overall))
    stop("'include_overall' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  if (is.null(subgroup_var)) return("Overall")
  if (!is.character(subgroup_var) || length(subgroup_var) == 0L ||
      anyNA(subgroup_var))
    stop("Subgroup variables must be a character vector without NA, or NULL.",
         call. = FALSE)
  unique(if (include_overall) c("Overall", subgroup_var) else subgroup_var)
}
