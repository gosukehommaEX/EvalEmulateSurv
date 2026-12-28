#' Print Method for \code{EvalStats} Objects
#'
#' @description
#' Prints the statistics of the two data sets side by side, followed by the
#' maximum relative absolute error (RAE) of each subgroup specification. RAEs
#' are shown in percent. An object that no longer has all columns and
#' attributes of \code{\link{comparestats}} is printed as a plain
#' \code{data.frame}.
#'
#' @param x            An object of class \code{EvalStats}.
#' @param digits       Non-negative integer. Number of decimal places of the
#'   estimates and confidence limits. Default \code{3}.
#' @param digits_rae   Non-negative integer. Number of decimal places of the
#'   relative absolute errors in percent. Default \code{1}.
#' @param kable        Logical. If \code{TRUE}, format the output with
#'   \code{knitr::kable()}. If \code{FALSE} (default), print plain text.
#' @param kable_format Character. Format of the \code{kable} output:
#'   \code{"pipe"} (default), \code{"simple"}, \code{"latex"}, or
#'   \code{"html"}. With \code{"html"}, the rows are grouped by subgroup
#'   specification if \code{kableExtra} is available, and in an interactive
#'   session the table opens in the Viewer.
#' @param ...          Passed to \code{print.data.frame()} when \code{x} is a
#'   subset of the columns; otherwise ignored.
#'
#' @return \code{x} invisibly.
#'
#' @seealso \code{\link{comparestats}}
#'
#' @export
print.EvalStats <- function(x, digits = 3L, digits_rae = 1L,
                            kable = FALSE, kable_format = "pipe", ...) {

  kable_format <- match.arg(kable_format,
                            c("pipe", "simple", "latex", "html"))

  # A subset of the columns loses the attributes: print it as a data.frame
  max_rae <- attr(x, "max_rae")
  if (is.null(max_rae)) {
    print(as.data.frame(x), ...)
    return(invisible(x))
  }

  .fmt     <- function(v) formatC(v, format = "f", digits = digits)
  .fmt_rae <- function(v) formatC(100 * v, format = "f", digits = digits_rae)
  .fmt_est <- function(est, lo, hi) {
    sprintf("%s [%s, %s]", .fmt(est), .fmt(lo), .fmt(hi))
  }

  # ---------------------------------------------------------------------------
  # Statistics
  # ---------------------------------------------------------------------------
  df <- data.frame(
    Stratum   = x$stratum,
    Arm       = x$arm,
    Statistic = .stat_label(x$statistic, x$time),
    g1        = .fmt_est(x$est_group1, x$lower_group1, x$upper_group1),
    g2        = .fmt_est(x$est_group2, x$lower_group2, x$upper_group2),
    Diff      = .fmt(x$diff),
    rae       = .fmt_rae(x$rae),
    rae_max   = .fmt_rae(x$rae_max),
    stringsAsFactors = FALSE
  )
  names(df)[4:8] <- c(attr(x, "label_group1"), attr(x, "label_group2"),
                      "Diff", "RAE %", "Max RAE %")
  align <- c("l", "l", "l", "r", "r", "r", "r", "r")
  if (is.null(attr(x, "arm_var"))) {
    df    <- df[, -2L]
    align <- align[-2L]
  }

  # ---------------------------------------------------------------------------
  # Maximum relative absolute error
  # ---------------------------------------------------------------------------
  df_max <- data.frame(
    Statistic = .stat_label(max_rae$statistic, max_rae$time),
    max_rae   = .fmt_rae(max_rae$max_rae),
    stringsAsFactors = FALSE
  )
  names(df_max)[2L] <- "Max RAE %"

  header <- c("Time variable"  = attr(x, "time_var"),
              "Event variable" = attr(x, "event_var"),
              "Arm variable"   = attr(x, "arm_var"),
              "CI level"       = paste0(.format_number(100 *
                                                         attr(x, "conf_level")),
                                        "%"))
  .print_report(
    title        = "Comparison of Summary Statistics",
    header       = header,
    tables       = list(
      "Statistics" = list(df = df, block = x$subgroup_spec, align = align),
      "Maximum RAE over strata, arms, and confidence limits" =
        list(df = df_max, block = max_rae$subgroup_spec, align = c("l", "r"))
    ),
    kable        = kable,
    kable_format = kable_format
  )
  invisible(x)
}
