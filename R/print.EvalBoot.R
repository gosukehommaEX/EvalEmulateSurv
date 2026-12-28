#' Print Method for \code{EvalBoot} Objects
#'
#' @description
#' Prints the observed metrics with their bootstrap reference distribution. An
#' object that no longer has all columns and attributes of
#' \code{\link{bootref}} is printed as a plain \code{data.frame}.
#'
#' @param x            An object of class \code{EvalBoot}.
#' @param digits       Non-negative integer. Number of decimal places of the
#'   metrics. Default \code{4}.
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
#' @seealso \code{\link{bootref}}
#'
#' @export
print.EvalBoot <- function(x, digits = 4L, kable = FALSE,
                           kable_format = "pipe", ...) {

  kable_format <- match.arg(kable_format,
                            c("pipe", "simple", "latex", "html"))

  # A subset of the columns loses the attributes: print it as a data.frame
  if (is.null(attr(x, "n_boot"))) {
    print(as.data.frame(x), ...)
    return(invisible(x))
  }

  .fmt      <- function(v) formatC(v, format = "f", digits = digits)
  level_str <- paste0(.format_number(100 * attr(x, "level")), "%")

  df <- data.frame(
    Stratum    = x$stratum,
    Metric     = toupper(x$metric),
    Observed   = .fmt(x$observed),
    Mean       = .fmt(x$boot_mean),
    SD         = .fmt(x$boot_sd),
    Median     = .fmt(x$boot_median),
    range      = sprintf("[%s, %s]", .fmt(x$boot_lower), .fmt(x$boot_upper)),
    Percentile = formatC(x$percentile, format = "f", digits = 1L),
    stringsAsFactors = FALSE
  )
  names(df)[7L] <- paste(level_str, "range")

  label1 <- attr(x, "label_group1")
  .print_report(
    title        = "Bootstrap Reference for the Metrics",
    header       = c(
      "Time variable"  = attr(x, "time_var"),
      "Event variable" = attr(x, "event_var"),
      "tau (NAUC/KS)"  = .format_number(attr(x, "tau")),
      "NAUC integral"  = attr(x, "nauc_method_int"),
      "Observed"       = paste(label1, "vs", attr(x, "label_group2")),
      "Reference"      = sprintf("%s vs %d random draws from %s", label1,
                                 attr(x, "n_boot"), label1)
    ),
    tables       = list(
      "Observed value and reference distribution" =
        list(df = df, block = x$subgroup_spec,
             align = c("l", "l", rep("r", 6L)))
    ),
    kable        = kable,
    kable_format = kable_format
  )
  invisible(x)
}
