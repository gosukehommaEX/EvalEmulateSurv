#' Split Two Groups into Strata
#'
#' @description
#' Rows with a missing subgroup value belong to no stratum and are left out.
#'
#' @param data_group1 A \code{data.frame} for group 1.
#' @param data_group2 A \code{data.frame} for group 2.
#' @param spec Character scalar. \code{"Overall"} or a specification.
#'
#' @return A named list with one element per stratum (sorted by label), each a
#'   list with the subsets \code{d1} and \code{d2}, either of which can have
#'   zero rows.
#'
#' @noRd
.split_strata <- function(data_group1, data_group2, spec) {
  strata_d1 <- .make_strata_col(data_group1, spec)
  strata_d2 <- .make_strata_col(data_group2, spec)
  strata    <- sort(unique(c(strata_d1, strata_d2)))
  if (length(strata) == 0L)
    stop(sprintf("All values of '%s' are missing.", spec), call. = FALSE)

  out <- lapply(strata, function(s) {
    list(d1 = data_group1[which(strata_d1 == s), , drop = FALSE],
         d2 = data_group2[which(strata_d2 == s), , drop = FALSE])
  })
  names(out) <- strata
  out
}
