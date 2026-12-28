#' Print Method for \code{EvalMetrics} Objects
#'
#' @description
#' Prints a formatted summary of an \code{EvalMetrics} object returned by
#' \code{\link{summarytable}}. Results are grouped by \code{subgroup_spec}
#' and displayed in two sections per block: descriptive statistics (N, events,
#' median survival time with CI) followed by evaluation metrics (NAUC, KS,
#' RMSE). The line width is computed dynamically from the content so that
#' separators always fit the output exactly.
#'
#' When \code{kable = TRUE}, the table is formatted using
#' \code{knitr::kable()}. For \code{kable_format = "html"}, additional
#' styling and row grouping are applied via \code{kableExtra} if available.
#' In an R Markdown or Quarto document, use the chunk option
#' \code{results = "asis"} to render the table.
#'
#' An object that no longer has all columns and attributes of
#' \code{\link{summarytable}} (e.g., after \code{x[, c("stratum", "nauc")]})
#' is printed as a plain \code{data.frame}.
#'
#' @param x            An object of class \code{EvalMetrics}.
#' @param digits       Non-negative integer. Number of decimal places for
#'   NAUC, K-S distance, and RMSE values. Default \code{4}.
#' @param digits_surv  Non-negative integer. Number of decimal places for
#'   median survival time and CI values. Default \code{2}.
#' @param kable        Logical. If \code{TRUE}, format output using
#'   \code{knitr::kable()}. If \code{FALSE} (default), display as plain
#'   text in the console.
#' @param kable_format Character. Format for \code{kable} output when
#'   \code{kable = TRUE}. One of \code{"pipe"} (default, Markdown),
#'   \code{"simple"}, \code{"latex"}, or \code{"html"}. When
#'   \code{"html"} and \code{kableExtra} is available, additional styling
#'   and subgroup row-grouping are applied via \code{kableExtra::pack_rows()},
#'   and in an interactive session the table opens in the Viewer.
#' @param ...          Passed to \code{print.data.frame()} when \code{x} is a
#'   subset of the columns; otherwise ignored.
#'
#' @return \code{x} invisibly.
#'
#' @importFrom knitr kable
#'
#' @export
print.EvalMetrics <- function(x, digits = 4L, digits_surv = 2L,
                              kable = FALSE, kable_format = "pipe", ...) {

  kable_format <- match.arg(kable_format,
                            c("pipe", "simple", "latex", "html"))

  # A subset of the columns loses the attributes: print it as a data.frame
  needed_cols <- c("subgroup_spec", "stratum", "n_group1", "n_group2",
                   "events_group1", "events_group2",
                   "median_group1", "median_ci_group1",
                   "median_group2", "median_ci_group2",
                   "nauc", "ks", "rmse",
                   "nauc_aggregate", "ks_aggregate", "rmse_aggregate")
  if (!all(needed_cols %in% names(x)) || is.null(attr(x, "conf_level"))) {
    print(as.data.frame(x), ...)
    return(invisible(x))
  }

  digits      <- as.integer(digits)
  digits_surv <- as.integer(digits_surv)
  tau_val     <- attr(x, "tau")
  time_var    <- attr(x, "time_var")
  ev_var      <- attr(x, "event_var")
  n_meth      <- attr(x, "nauc_method_avg")
  n_int       <- attr(x, "nauc_method_int")
  k_meth      <- attr(x, "ks_method_avg")
  r_meth      <- attr(x, "rmse_method_avg")
  n_pts       <- attr(x, "n_points")
  conf_lv     <- attr(x, "conf_level")
  lbl1        <- attr(x, "label_group1")
  lbl2        <- attr(x, "label_group2")

  # ---------------------------------------------------------------------------
  # Build header lines
  # ---------------------------------------------------------------------------
  tau_str  <- .format_number(tau_val)
  conf_str <- paste0(.format_number(100 * conf_lv), "% CI")
  agg_str  <- sprintf("NAUC = %s | KS = %s | RMSE = %s",
                      n_meth, k_meth, r_meth)
  rmse_str <- sprintf("full observation range (#points = %d)", n_pts)
  ci_str   <- paste(conf_str, "(Greenwood + log transformation)")

  hdr_lines <- c(
    sprintf(" Time variable  : %s", time_var),
    sprintf(" Event variable : %s", ev_var),
    sprintf(" tau (NAUC/KS)  : %s", tau_str),
    sprintf(" NAUC integral  : %s", n_int),
    sprintf(" RMSE range     : %s", rmse_str),
    sprintf(" Median CI      : %s", ci_str),
    sprintf(" Aggregation    : %s", agg_str)
  )

  specs <- unique(x$subgroup_spec)

  # ---------------------------------------------------------------------------
  # Plain text output
  # ---------------------------------------------------------------------------
  if (!kable) {

    # Column widths
    stratum_w    <- max(nchar(x$stratum), nchar("[Aggregate]"),
                        nchar("Stratum")) + 1L
    lbl_w        <- max(nchar(lbl1), nchar(lbl2), nchar("Group")) + 1L
    n_w          <- 6L
    ev_w         <- 6L
    median_w     <- max(digits_surv + 4L, nchar("Median")) + 1L
    ci_w         <- max(2L * (digits_surv + 4L) + 4L, nchar("CI")) + 1L
    metric_w     <- max(digits + 2L, nchar("NAUC"), nchar("KS"),
                        nchar("RMSE")) + 1L

    col_total_w <- 1L + stratum_w + 1L + lbl_w +
      1L + n_w + 1L + ev_w +
      1L + median_w + 1L + ci_w +
      2L + metric_w + 1L + metric_w + 1L + metric_w

    total_w  <- max(col_total_w, max(nchar(hdr_lines)) + 1L)
    sep_eq   <- paste(rep("=", total_w), collapse = "")
    sep_dash <- paste(rep("-", total_w), collapse = "")

    # Format strings
    fmt_hdr <- sprintf(
      " %%-%ds %%-%ds %%%ds %%%ds %%%ds %%-%ds  %%%ds %%%ds %%%ds\n",
      stratum_w, lbl_w, n_w, ev_w, median_w, ci_w,
      metric_w, metric_w, metric_w)

    fmt_row <- sprintf(
      "  %%-%ds %%-%ds %%%dd %%%dd %%%d.%df %%-%ds  %%%d.%df %%%d.%df %%%d.%df\n",
      stratum_w - 1L, lbl_w - 1L, n_w, ev_w,
      median_w, digits_surv, ci_w,
      metric_w, digits, metric_w, digits, metric_w, digits)

    # Format string for group 2 row: metrics columns left blank
    fmt_row2 <- sprintf(
      "  %%-%ds %%-%ds %%%dd %%%dd %%%d.%df %%-%ds\n",
      stratum_w - 1L, lbl_w - 1L, n_w, ev_w,
      median_w, digits_surv, ci_w)

    fmt_agg <- sprintf(
      "  %%-%ds %%-%ds %%%ds %%%ds %%%ds %%-%ds  %%%d.%df %%%d.%df %%%d.%df\n",
      stratum_w - 1L, lbl_w - 1L, n_w, ev_w, median_w, ci_w,
      metric_w, digits, metric_w, digits, metric_w, digits)

    cat(sep_eq, "\n")
    cat(" EvalEmulateSurv: Emulation Evaluation Metrics\n")
    cat(sep_eq, "\n")
    for (hl in hdr_lines) cat(hl, "\n")
    cat(sep_dash, "\n")
    cat(sprintf(fmt_hdr,
                "Stratum", "Group", "N", "Events",
                "Median", conf_str,
                "NAUC", "KS", "RMSE"))
    cat(sep_dash, "\n")

    for (sp in specs) {
      rows <- x[x$subgroup_spec == sp, ]
      cat(sprintf(" [%s]\n", sp))

      for (i in seq_len(nrow(rows))) {
        r <- rows[i, ]

        # Group 1 row
        cat(sprintf(fmt_row,
                    r$stratum, lbl1,
                    r$n_group1, r$events_group1,
                    r$median_group1, r$median_ci_group1,
                    r$nauc, r$ks, r$rmse))
        # Group 2 row: descriptive stats only, metrics left blank
        cat(sprintf(fmt_row2,
                    "", lbl2,
                    r$n_group2, r$events_group2,
                    r$median_group2, r$median_ci_group2))
      }

      if (sp != "Overall" && !is.na(rows$nauc_aggregate[1])) {
        cat(sprintf(fmt_agg,
                    "[Aggregate]", "", "", "", "", "",
                    rows$nauc_aggregate[1],
                    rows$ks_aggregate[1],
                    rows$rmse_aggregate[1]))
      }
      cat("\n")
    }
    cat(sep_eq, "\n")

  } else {

    # -------------------------------------------------------------------------
    # kable output
    # -------------------------------------------------------------------------

    fmt_surv <- function(v) {
      if (is.na(v)) "NA" else formatC(v, format = "f", digits = digits_surv)
    }
    fmt_metric <- function(v) formatC(v, format = "f", digits = digits)

    rows_list <- lapply(specs, function(sp) {
      rows <- x[x$subgroup_spec == sp, ]

      # Two rows per stratum (group1 / group2), metric repeated
      df_str <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
        r <- rows[i, ]
        rbind(
          data.frame(
            Stratum  = r$stratum, Group = lbl1,
            N        = r$n_group1, Events = r$events_group1,
            Median   = fmt_surv(r$median_group1),
            CI       = r$median_ci_group1,
            NAUC     = fmt_metric(r$nauc),
            KS       = fmt_metric(r$ks),
            RMSE     = fmt_metric(r$rmse),
            check.names = FALSE, stringsAsFactors = FALSE),
          data.frame(
            Stratum  = "", Group = lbl2,
            N        = r$n_group2, Events = r$events_group2,
            Median   = fmt_surv(r$median_group2),
            CI       = r$median_ci_group2,
            NAUC     = "",
            KS       = "",
            RMSE     = "",
            check.names = FALSE, stringsAsFactors = FALSE)
        )
      }))

      if (sp != "Overall" && !is.na(rows$nauc_aggregate[1])) {
        agg_row <- data.frame(
          Stratum = "[Aggregate]", Group = "",
          N = "", Events = "", Median = "", CI = "",
          NAUC  = fmt_metric(rows$nauc_aggregate[1]),
          KS    = fmt_metric(rows$ks_aggregate[1]),
          RMSE  = fmt_metric(rows$rmse_aggregate[1]),
          check.names = FALSE, stringsAsFactors = FALSE)
        df_str <- rbind(df_str, agg_row)
      }
      df_str
    })

    kable_df           <- do.call(rbind, rows_list)
    rownames(kable_df) <- NULL

    names(kable_df)[names(kable_df) == "CI"] <- conf_str

    caption <- sprintf(
      paste0("Emulation Evaluation Metrics | ",
             "time: %s | event: %s | tau: %s | ",
             "NAUC integral: %s | ",
             "RMSE: full range (#pts=%d) | ",
             "Median CI: %s Greenwood+log | ",
             "Agg: NAUC=%s, KS=%s, RMSE=%s"),
      time_var, ev_var, tau_str, n_int, n_pts, conf_str,
      n_meth, k_meth, r_meth
    )
    # kable() escapes the cells but not the caption
    if (kable_format == "latex")
      caption <- gsub(" | ", "; ", gsub("([%#_&$])", "\\\\\\1", caption),
                      fixed = TRUE)

    tbl <- knitr::kable(
      kable_df,
      format  = kable_format,
      escape  = TRUE,
      align   = c("l", "l", "r", "r", "r", "l", "r", "r", "r"),
      caption = caption
    )

    if (kable_format == "html" &&
        requireNamespace("kableExtra", quietly = TRUE)) {

      tbl <- kableExtra::kable_styling(
        tbl,
        bootstrap_options = c("striped", "hover", "condensed", "responsive"),
        full_width        = FALSE,
        position          = "center"
      )

      row_offset <- 0L
      for (sp in specs) {
        rows    <- x[x$subgroup_spec == sp, ]
        n_rows  <- nrow(rows)
        has_agg <- sp != "Overall" && !is.na(rows$nauc_aggregate[1])
        # 2 rows per stratum (group1 + group2) + optional aggregate
        n_block <- n_rows * 2L + if (has_agg) 1L else 0L

        tbl <- kableExtra::pack_rows(
          tbl, sp,
          row_offset + 1L,
          row_offset + n_block,
          bold          = TRUE,
          label_row_css = "border-top: 2px solid #555; font-weight: bold;"
        )
        row_offset <- row_offset + n_block
      }
    }

    print(tbl)
  }

  invisible(x)
}
