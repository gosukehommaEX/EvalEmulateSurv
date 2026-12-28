#' Aggregate a Metric across Strata
#'
#' @description
#' Strata whose metric is \code{NA} are left out of both the numerator and
#' the denominator of the average.
#'
#' @param by_stratum A \code{data.frame} returned by
#'   \code{.metric_by_stratum()}.
#' @param metric_name Character scalar. Column to aggregate.
#' @param method_avg Character scalar. \code{"weighted"} (by \code{n_total})
#'   or \code{"simple"}.
#'
#' @return A \code{data.frame} with one row per specification and columns
#'   \code{subgroup_spec} and \code{<metric_name>_aggregate}.
#'
#' @noRd
.aggregate_strata <- function(by_stratum, metric_name, method_avg) {
  specs <- unique(by_stratum$subgroup_spec)
  value <- vapply(specs, function(sp) {
    rows <- by_stratum[by_stratum$subgroup_spec == sp &
                         !is.na(by_stratum[[metric_name]]), ]
    if (nrow(rows) == 0L) return(NA_real_)
    w <- if (method_avg == "weighted") rows$n_total else rep(1, nrow(rows))
    weighted.mean(rows[[metric_name]], w)
  }, numeric(1))

  out <- data.frame(subgroup_spec = specs, value = unname(value),
                    stringsAsFactors = FALSE)
  names(out)[2L] <- paste0(metric_name, "_aggregate")
  out
}
