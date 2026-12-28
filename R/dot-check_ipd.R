#' Validate the Time and Event Columns of an IPD Data Frame
#'
#' @description
#' Checks that the time and event columns exist and are usable, converts the
#' event indicator to integer 0/1, and removes rows with a missing time or
#' event (with a warning).
#'
#' @param data A \code{data.frame} returned by \code{load_ipd()}.
#' @param time_var Character. Name of the time-to-event column.
#' @param event_var Character. Name of the event indicator column.
#' @param data_name Character. Argument name used in messages.
#'
#' @return \code{data} without rows with a missing time or event, with
#'   \code{event_var} stored as integer 0/1.
#'
#' @noRd
.check_ipd <- function(data, time_var, event_var, data_name) {
  for (v in c(time_var, event_var)) {
    if (!v %in% names(data))
      stop(sprintf("'%s' not found in %s.", v, data_name), call. = FALSE)
  }

  time_vec <- data[[time_var]]
  if (!is.numeric(time_vec))
    stop(sprintf("'%s' in %s must be numeric.", time_var, data_name),
         call. = FALSE)
  if (any(time_vec < 0 | is.infinite(time_vec), na.rm = TRUE))
    stop(sprintf("'%s' in %s must be finite and non-negative.",
                 time_var, data_name), call. = FALSE)

  # as.character() first: as.integer() on a factor returns the level codes
  event_chr <- as.character(data[[event_var]])
  event_chr[event_chr %in% "TRUE"]  <- "1"
  event_chr[event_chr %in% "FALSE"] <- "0"
  event_num <- suppressWarnings(as.numeric(event_chr))
  bad       <- !is.na(event_chr) & !(event_num %in% c(0, 1))
  if (any(bad))
    stop(sprintf("'%s' in %s must be coded 1 = event, 0 = censored (found: %s).",
                 event_var, data_name,
                 paste(utils::head(unique(event_chr[bad]), 5L),
                       collapse = ", ")), call. = FALSE)
  data[[event_var]] <- as.integer(event_num)

  valid <- !is.na(time_vec) & !is.na(event_num)
  if (!any(valid))
    stop(sprintf("%s has no rows with non-missing '%s' and '%s'.",
                 data_name, time_var, event_var), call. = FALSE)
  if (!all(valid))
    warning(sprintf("%d row(s) with missing '%s' or '%s' removed from %s.",
                    sum(!valid), time_var, event_var, data_name),
            call. = FALSE)

  data[valid, , drop = FALSE]
}
