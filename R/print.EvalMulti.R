#' Print Method for \code{EvalMulti} Objects
#'
#' @description
#' Prints the summaries of the metrics, of the summary statistics, and of the
#' maximum relative absolute error (RAE) over the emulated data sets. The
#' columns \code{Diff} and \code{RAE \%} are means over the data sets, and RAEs
#' are shown in percent.
#'
#' @param x            An object of class \code{EvalMulti}.
#' @param digits       Non-negative integer. Number of decimal places of the
#'   metrics. Default \code{4}.
#' @param digits_stats Non-negative integer. Number of decimal places of the
#'   summary statistics. Default \code{3}.
#' @param digits_rae   Non-negative integer. Number of decimal places of the
#'   relative absolute errors in percent. Default \code{1}.
#' @param kable        Logical. If \code{TRUE}, format the output with
#'   \code{knitr::kable()}. If \code{FALSE} (default), print plain text.
#' @param kable_format Character. Format of the \code{kable} output:
#'   \code{"pipe"} (default), \code{"simple"}, \code{"latex"}, or
#'   \code{"html"}. With \code{"html"}, the rows are grouped by subgroup
#'   specification if \code{kableExtra} is available, and in an interactive
#'   session the table opens in the Viewer.
#' @param ...          Ignored.
#'
#' @return \code{x} invisibly.
#'
#' @seealso \code{\link{summarymulti}}
#'
#' @export
print.EvalMulti <- function(x, digits = 4L, digits_stats = 3L,
                            digits_rae = 1L, kable = FALSE,
                            kable_format = "pipe", ...) {

  kable_format <- match.arg(kable_format,
                            c("pipe", "simple", "latex", "html"))

  # Columns shared by the three tables
  .summary_cols <- function(d, dg, scale = 1) {
    .fmt <- function(v) formatC(scale * v, format = "f", digits = dg)
    data.frame(Sets = as.character(d$n_sets),
               Mean = .fmt(d$mean), SD  = .fmt(d$sd),
               Min  = .fmt(d$min),  Max = .fmt(d$max),
               stringsAsFactors = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Metrics
  # ---------------------------------------------------------------------------
  df_metrics <- data.frame(Stratum = x$metrics$stratum,
                           Metric  = toupper(x$metrics$metric),
                           .summary_cols(x$metrics, digits),
                           stringsAsFactors = FALSE)

  # ---------------------------------------------------------------------------
  # Summary statistics
  # ---------------------------------------------------------------------------
  df_stats <- data.frame(
    Stratum   = x$stats$stratum,
    Arm       = x$stats$arm,
    Statistic = .stat_label(x$stats$statistic, x$stats$time),
    original  = formatC(x$stats$original, format = "f", digits = digits_stats),
    .summary_cols(x$stats, digits_stats),
    mean_diff = formatC(x$stats$mean_diff, format = "f",
                        digits = digits_stats),
    mean_rae  = formatC(100 * x$stats$mean_rae, format = "f",
                        digits = digits_rae),
    stringsAsFactors = FALSE
  )
  names(df_stats)[c(4L, 10L, 11L)] <- c(attr(x, "label_group1"), "Diff",
                                        "RAE %")
  align <- c("l", "l", "l", rep("r", 8L))
  if (is.null(attr(x, "arm_var"))) {
    df_stats <- df_stats[, -2L]
    align    <- align[-2L]
  }

  # ---------------------------------------------------------------------------
  # Maximum relative absolute error
  # ---------------------------------------------------------------------------
  df_max <- data.frame(Statistic = .stat_label(x$max_rae$statistic,
                                               x$max_rae$time),
                       .summary_cols(x$max_rae, digits_rae, scale = 100),
                       stringsAsFactors = FALSE)

  .print_report(
    title        = sprintf("Evaluation of %d Emulated Data Sets",
                           attr(x, "n_sets")),
    header       = c("Time variable"  = attr(x, "time_var"),
                     "Event variable" = attr(x, "event_var"),
                     "Arm variable"   = attr(x, "arm_var"),
                     "tau (NAUC/KS)"  = .format_number(attr(x, "tau")),
                     "NAUC integral"  = attr(x, "nauc_method_int")),
    tables       = list(
      "Metrics" = list(df = df_metrics, block = x$metrics$subgroup_spec,
                       align = c("l", "l", rep("r", 5L))),
      "Summary statistics" = list(df = df_stats,
                                  block = x$stats$subgroup_spec,
                                  align = align),
      "Maximum RAE (%) over strata, arms, and confidence limits" =
        list(df = df_max, block = x$max_rae$subgroup_spec,
             align = c("l", rep("r", 5L)))
    ),
    kable        = kable,
    kable_format = kable_format
  )
  invisible(x)
}
