#' Compute a Metric in Every Stratum of Every Specification
#'
#' @param data_group1 A validated \code{data.frame} for group 1.
#' @param data_group2 A validated \code{data.frame} for group 2.
#' @param specs Character vector of specifications.
#' @param metric_fun Function of the two stratum subsets that returns a named
#'   numeric vector.
#' @param metric_names Character vector. Names returned by \code{metric_fun}.
#' @param metric_label Character scalar used in the warning message.
#'
#' @return A \code{data.frame} with columns \code{subgroup_spec},
#'   \code{stratum}, \code{n_group1}, \code{n_group2}, \code{n_total}, and
#'   \code{metric_names}. The metric is \code{NA}, with a warning, when a
#'   stratum is empty in one group.
#'
#' @noRd
.metric_by_stratum <- function(data_group1, data_group2, specs, metric_fun,
                               metric_names, metric_label) {
  rows <- lapply(specs, function(sp) {
    strata <- .split_strata(data_group1, data_group2, sp)
    lapply(names(strata), function(s) {
      n1 <- nrow(strata[[s]]$d1)
      n2 <- nrow(strata[[s]]$d2)
      if (n1 == 0L || n2 == 0L) {
        warning(sprintf(
          "Spec '%s', stratum '%s': empty subset in one group. %s set to NA.",
          sp, s, metric_label
        ), call. = FALSE)
        value <- rep(NA_real_, length(metric_names))
      } else {
        value <- metric_fun(strata[[s]]$d1, strata[[s]]$d2)[metric_names]
      }
      data.frame(subgroup_spec    = sp,
                 stratum          = s,
                 n_group1         = n1,
                 n_group2         = n2,
                 n_total          = n1 + n2,
                 as.list(setNames(value, metric_names)),
                 stringsAsFactors = FALSE)
    })
  })

  by_stratum           <- do.call(rbind, unlist(rows, recursive = FALSE))
  rownames(by_stratum) <- NULL
  by_stratum
}
