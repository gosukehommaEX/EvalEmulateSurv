#' Summarise a Value over Several Emulated Data Sets
#'
#' @param by_set A \code{data.frame} in long format with one row per set and
#'   key.
#' @param keys Character vector. Columns that identify a row within a set.
#' @param value Character scalar. Column to summarise.
#'
#' @return A \code{data.frame} with the key columns, ordered as in
#'   \code{summarytable()}, and \code{n_sets} (number of sets with a
#'   non-missing value), \code{mean}, \code{sd}, \code{min}, and \code{max}.
#'   The statistics are \code{NA} when no set has a value.
#'
#' @noRd
.summarise_sets <- function(by_set, keys, value) {
  key   <- do.call(paste, c(by_set[keys], sep = "\r"))
  first <- !duplicated(key)
  stats <- vapply(unique(key), function(k) {
    v <- by_set[[value]][key == k]
    v <- v[!is.na(v)]
    if (length(v) == 0L) return(c(0, rep(NA_real_, 4L)))
    c(length(v), mean(v), stats::sd(v), min(v), max(v))
  }, numeric(5))

  out           <- by_set[first, keys, drop = FALSE]
  rownames(out) <- NULL
  out$n_sets    <- as.integer(stats[1L, ])
  out$mean      <- stats[2L, ]
  out$sd        <- stats[3L, ]
  out$min       <- stats[4L, ]
  out$max       <- stats[5L, ]

  # A stratum that is missing in the first set would otherwise come last
  if ("stratum" %in% keys) {
    out <- out[order(match(out$subgroup_spec, unique(out$subgroup_spec)),
                     out$stratum == "[Aggregate]", out$stratum), ]
    rownames(out) <- NULL
  }
  out
}
