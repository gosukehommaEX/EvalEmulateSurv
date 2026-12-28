#' Reshape the Metrics of an \code{EvalMetrics} Object to Long Format
#'
#' @param x An object returned by \code{summarytable()}.
#'
#' @return A \code{data.frame} with one row per stratum and metric and columns
#'   \code{subgroup_spec}, \code{stratum}, \code{n_group1}, \code{n_group2},
#'   \code{metric}, and \code{value}. The aggregate of each specification
#'   follows its strata with \code{stratum = "[Aggregate]"}.
#'
#' @noRd
.metrics_long <- function(x) {
  metrics <- c("nauc", "ks", "rmse")
  rows <- lapply(unique(x$subgroup_spec), function(sp) {
    d   <- as.data.frame(x)[x$subgroup_spec == sp, ]
    out <- lapply(seq_len(nrow(d)), function(i) {
      data.frame(subgroup_spec = sp,
                 stratum       = d$stratum[i],
                 n_group1      = d$n_group1[i],
                 n_group2      = d$n_group2[i],
                 metric        = metrics,
                 value         = unlist(d[i, metrics], use.names = FALSE),
                 stringsAsFactors = FALSE)
    })
    if (sp != "Overall") {
      agg <- data.frame(subgroup_spec = sp,
                        stratum       = "[Aggregate]",
                        n_group1      = sum(d$n_group1),
                        n_group2      = sum(d$n_group2),
                        metric        = metrics,
                        value         = unlist(d[1L, paste0(metrics,
                                                            "_aggregate")],
                                               use.names = FALSE),
                        stringsAsFactors = FALSE)
      out <- c(out, list(agg))
    }
    do.call(rbind, out)
  })
  out           <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
