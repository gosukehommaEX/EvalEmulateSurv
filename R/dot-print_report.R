#' Print Tables Grouped by Subgroup Specification
#'
#' @param title Character scalar. Title of the report.
#' @param header Named character vector. Settings shown above the tables.
#' @param tables Named list. Each element is a list with \code{df} (a
#'   \code{data.frame} of character columns whose names are the column
#'   headers), \code{block} (the specification of each row), and \code{align}
#'   (\code{"l"} or \code{"r"} for each column). The names are the captions.
#' @param kable Logical scalar. \code{FALSE} for plain text.
#' @param kable_format Character scalar. Format passed to
#'   \code{knitr::kable()}.
#'
#' @return \code{NULL} invisibly.
#'
#' @noRd
.print_report <- function(title, header, tables, kable, kable_format) {

  # ---------------------------------------------------------------------------
  # Plain text output
  # ---------------------------------------------------------------------------
  if (!kable) {
    # Pad the cells of each table, with the column headers in the first line
    body <- lapply(tables, function(tb) {
      cells <- rbind(names(tb$df), as.matrix(tb$df))
      width <- apply(nchar(cells), 2L, max)
      for (j in seq_along(width)) {
        cells[, j] <- formatC(cells[, j], width = width[j],
                              flag = if (tb$align[j] == "l") "-" else "")
      }
      apply(cells, 1L, paste, collapse = "  ")
    })
    hdr_lines <- sprintf(" %s : %s", format(names(header)), header)
    total_w   <- max(nchar(c(hdr_lines, title)) + 1L,
                     nchar(unlist(body)) + 3L)
    sep_eq    <- strrep("=", total_w)
    sep_dash  <- strrep("-", total_w)

    cat(sep_eq, paste0(" EvalEmulateSurv: ", title), sep_eq, hdr_lines,
        sep = "\n")
    for (tb_name in names(tables)) {
      block <- tables[[tb_name]]$block
      lines <- body[[tb_name]]
      cat(sep_dash, paste0(" ", tb_name), sep_dash,
          paste0("  ", lines[1L]), sep_dash, sep = "\n")
      for (sp in unique(block)) {
        cat(sprintf(" [%s]", sp), paste0("  ", lines[-1L][block == sp]),
            sep = "\n")
      }
    }
    cat(sep_eq, "\n", sep = "")
    return(invisible(NULL))
  }

  # ---------------------------------------------------------------------------
  # kable output
  # ---------------------------------------------------------------------------
  use_extra <- kable_format == "html" &&
    requireNamespace("kableExtra", quietly = TRUE)

  for (tb_name in names(tables)) {
    tb      <- tables[[tb_name]]
    caption <- paste0(title, ": ", tb_name, " (",
                      paste(names(header), header, sep = ": ",
                            collapse = "; "), ")")
    # kable() escapes the cells but not the caption
    if (kable_format == "latex")
      caption <- gsub("([%#_&$])", "\\\\\\1", caption)

    df    <- tb$df
    align <- tb$align
    # The specification is a column unless kableExtra shows it as a row group
    if (!use_extra) {
      df    <- cbind(Subgroup = tb$block, df, stringsAsFactors = FALSE)
      align <- c("l", align)
    }
    rownames(df) <- NULL
    tbl <- knitr::kable(df, format = kable_format, escape = TRUE,
                        align = align, caption = caption)

    if (use_extra) {
      tbl <- kableExtra::kable_styling(
        tbl,
        bootstrap_options = c("striped", "hover", "condensed", "responsive"),
        full_width        = FALSE,
        position          = "center"
      )
      for (sp in unique(tb$block)) {
        rows <- which(tb$block == sp)
        tbl  <- kableExtra::pack_rows(tbl, sp, min(rows), max(rows),
                                      bold = TRUE)
      }
    }
    print(tbl)
  }
  invisible(NULL)
}
