#' Evaluate Several Emulated Data Sets against One Original Data Set
#'
#' @description
#' Applies \code{\link{summarytable}} and \code{\link{comparestats}} to each
#' of several emulated data sets (e.g., generated with different random seeds)
#' and summarises the metrics and the summary statistics by their mean,
#' standard deviation, minimum, and maximum.
#'
#' @details
#' All data sets are compared with \code{data_group1} using the same
#' \code{tau}. A data set in which a stratum is empty, or in which a statistic
#' is not estimable, is left out of the summary of that row. The number of
#' data sets used is given in \code{n_sets}, and a warning is shown when it is
#' smaller than the number of data sets. The mean of a statistic such as the
#' median survival time over the remaining data sets should then be read with
#' care, because the left-out values are often the large ones.
#'
#' When \code{arm_var} is given, the metrics are computed for all patients
#' together (\code{"Overall"}), for each arm, and for each combination of a
#' subgroup and an arm, i.e., with the specifications \code{arm_var} and
#' \code{"<subgroup>:<arm_var>"} in the place of \code{"<subgroup>"}. The
#' aggregates are then averages over the subgroups and arms, as in Zhao et al.
#' (2025).
#'
#' The mean of a hazard ratio is the arithmetic mean over the data sets.
#'
#' When all emulated data sets are stored in one \code{data.frame} with a
#' column for the data set number (e.g., \code{SET}), use
#' \code{split(x, x$SET)} to obtain \code{data_list}.
#'
#' @param data_group1      Input for group 1 (e.g., original IPD). A
#'   \code{data.frame} or tibble, or a path to a \code{.csv}, \code{.RData},
#'   or \code{.rda} file. See \code{\link{load_ipd}} for details.
#' @param data_list        List of two or more emulated data sets, each in one
#'   of the formats accepted for \code{data_group1}, or a character vector of
#'   file paths. The names are used to label the data sets.
#' @param time_var         Character. Name of the time-to-event column.
#'   Default \code{"TIME"}.
#' @param event_var        Character. Name of the event indicator column
#'   (1 = event, 0 = censored). Default \code{"EVENT"}.
#' @param tau              Numeric scalar. Truncation time for NAUC and K-S
#'   distance. If \code{NULL} (default), the maximum observed time over all
#'   data sets.
#' @param subgroup_vars    Character vector or \code{NULL}. Subgroup
#'   specifications, as in \code{\link{summarytable}}.
#' @param times            Numeric vector or \code{NULL}. Times at which S(t)
#'   is compared. See \code{\link{comparestats}}.
#' @param tau_rmst         Numeric scalar or \code{NULL}. Truncation time of
#'   the RMST. See \code{\link{comparestats}}.
#' @param arm_var          Character or \code{NULL}. Name of the column with
#'   the treatment arm. If given, the statistics are computed by arm and the
#'   hazard ratio is compared (see \code{\link{comparestats}}), and the metrics
#'   are also computed by arm (see Details).
#' @param arm_ref          Character or \code{NULL}. Reference arm of the
#'   hazard ratio. See \code{\link{comparestats}}.
#' @param n_points         Positive integer. Number of evaluation points for
#'   the RMSE. Default \code{100L}.
#' @param conf_level       Numeric in \code{(0, 1)}. Confidence level used for
#'   \code{rae_max}. Default \code{0.95}.
#' @param label_group1     Character. Label for group 1 in the \code{print()}
#'   output. Default \code{"g1"}.
#' @param label_group2     Character. Label for the emulated data sets in the
#'   \code{print()} output. Default \code{"g2"}.
#' @param nauc_method_avg  Character. Aggregation method for NAUC,
#'   \code{"weighted"} (default) or \code{"simple"}.
#' @param ks_method_avg    Character. Aggregation method for K-S distance,
#'   \code{"simple"} (default) or \code{"weighted"}.
#' @param rmse_method_avg  Character. Aggregation method for RMSE,
#'   \code{"simple"} (default) or \code{"weighted"}.
#' @param nauc_method_int  Character. How the NAUC integral is computed,
#'   \code{"exact"} (default) or \code{"right"}. See \code{\link{nauc}}.
#'
#' @return An object of class \code{EvalMulti}, a list of
#'   \code{data.frame}s:
#' \describe{
#'   \item{\code{metrics}}{Summary of each metric per stratum:
#'     \code{subgroup_spec}, \code{stratum}, \code{metric}, \code{n_sets},
#'     \code{mean}, \code{sd}, \code{min}, and \code{max}.}
#'   \item{\code{stats}}{Summary of the estimates of the emulated data sets
#'     per stratum, arm, and statistic, with the estimate of the original data
#'     (\code{original}), the mean difference (\code{mean_diff}), and the mean
#'     relative absolute error (\code{mean_rae}).}
#'   \item{\code{max_rae}}{Summary of the maximum relative absolute error per
#'     specification and statistic.}
#'   \item{\code{metrics_by_set}, \code{stats_by_set},
#'     \code{max_rae_by_set}}{Values of each data set, identified by the
#'     column \code{set}.}
#' }
#'
#' @references
#' Zhao, Z., Ren, Z., Zhai, G., Hu, F., Ma, W., Xie, E., and Shi, Q. (2025).
#' SynthIPD: assumption-lean synthetic individual patient data generation.
#' arXiv:2509.16466v1.
#'
#' @seealso \code{\link{summarytable}}, \code{\link{comparestats}}
#'
#' @examples
#' # The first data set is taken as the original IPD, the others as emulated
#' ipd_list <- lapply(1:4, function(s) {
#'   ipd <- gen_dummy_data(seed = s)
#'   ipd[ipd$TYPE == "OS", ]
#' })
#' res <- summarymulti(
#'   data_group1   = ipd_list[[1]],
#'   data_list     = ipd_list[-1],
#'   tau           = 36,
#'   subgroup_vars = "SEX",
#'   times         = 12,
#'   arm_var       = "GROUP",
#'   arm_ref       = "2",
#'   label_group1  = "Original",
#'   label_group2  = "Emulated"
#' )
#' res
#'
#' # Values of each data set
#' head(res$metrics_by_set)
#'
#' @export
summarymulti <- function(data_group1,
                         data_list,
                         time_var        = "TIME",
                         event_var       = "EVENT",
                         tau             = NULL,
                         subgroup_vars   = NULL,
                         times           = NULL,
                         tau_rmst        = NULL,
                         arm_var         = NULL,
                         arm_ref         = NULL,
                         n_points        = 100L,
                         conf_level      = 0.95,
                         label_group1    = "g1",
                         label_group2    = "g2",
                         nauc_method_avg = c("weighted", "simple"),
                         ks_method_avg   = c("simple", "weighted"),
                         rmse_method_avg = c("simple", "weighted"),
                         nauc_method_int = c("exact", "right")) {

  nauc_method_avg <- match.arg(nauc_method_avg)
  ks_method_avg   <- match.arg(ks_method_avg)
  rmse_method_avg <- match.arg(rmse_method_avg)
  nauc_method_int <- match.arg(nauc_method_int)

  # ---------------------------------------------------------------------------
  # Step 1: Load and validate the input
  # ---------------------------------------------------------------------------
  if (is.character(data_list)) data_list <- as.list(data_list)
  if (!is.list(data_list) || is.data.frame(data_list) || length(data_list) < 2L)
    stop(paste("'data_list' must be a list of two or more data sets, or a",
               "vector of file paths."), call. = FALSE)
  set_names <- names(data_list)
  if (is.null(set_names)) set_names <- as.character(seq_along(data_list))
  if (anyNA(set_names) || any(set_names == "") || anyDuplicated(set_names) > 0L)
    stop("The names of 'data_list' must be unique and not empty.",
         call. = FALSE)

  data_group1 <- .check_ipd(load_ipd(data_group1), time_var, event_var,
                            "data_group1")
  data_list   <- lapply(seq_along(data_list), function(i) {
    .check_ipd(load_ipd(data_list[[i]]), time_var, event_var,
               sprintf("data_list[[\"%s\"]]", set_names[i]))
  })

  # tau is common to all data sets
  tau <- .check_tau(tau, max(data_group1[[time_var]],
                             vapply(data_list, function(d) max(d[[time_var]]),
                                    numeric(1))))

  # The metrics compare the curves of the same arm
  metric_vars <- subgroup_vars
  if (!is.null(arm_var))
    metric_vars <- c(arm_var, sprintf("%s:%s", subgroup_vars, arm_var))

  # ---------------------------------------------------------------------------
  # Step 2: Evaluate each data set. The warnings about empty strata and
  # statistics that are not estimable are replaced by one warning in Step 4.
  # ---------------------------------------------------------------------------
  .add_set <- function(d, i) {
    data.frame(set = set_names[i], d, row.names = NULL,
               stringsAsFactors = FALSE)
  }
  res <- suppressWarnings(lapply(seq_along(data_list), function(i) {
    metrics <- summarytable(
      data_group1     = data_group1,     data_group2     = data_list[[i]],
      time_var        = time_var,        event_var       = event_var,
      tau             = tau,             subgroup_vars   = metric_vars,
      n_points        = n_points,        conf_level      = conf_level,
      nauc_method_avg = nauc_method_avg, ks_method_avg   = ks_method_avg,
      rmse_method_avg = rmse_method_avg, nauc_method_int = nauc_method_int
    )
    stats   <- comparestats(
      data_group1   = data_group1,   data_group2 = data_list[[i]],
      time_var      = time_var,      event_var   = event_var,
      subgroup_vars = subgroup_vars, times       = times,
      tau_rmst      = tau_rmst,      arm_var     = arm_var,
      arm_ref       = arm_ref,       conf_level  = conf_level
    )
    list(metrics  = .add_set(.metrics_long(metrics), i),
         stats    = .add_set(as.data.frame(stats), i),
         max_rae  = .add_set(attr(stats, "max_rae"), i),
         n_points = attr(metrics, "n_points"),
         arm_ref  = attr(stats, "arm_ref"))
  }))
  .bind <- function(name) do.call(rbind, lapply(res, `[[`, name))
  metrics_by_set <- .bind("metrics")
  stats_by_set   <- .bind("stats")
  max_rae_by_set <- .bind("max_rae")

  # ---------------------------------------------------------------------------
  # Step 3: Summarise over the data sets
  # ---------------------------------------------------------------------------
  metrics <- .summarise_sets(metrics_by_set,
                             c("subgroup_spec", "stratum", "metric"), "value")

  key_stats <- c("subgroup_spec", "stratum", "arm", "statistic", "time")
  stats     <- .summarise_sets(stats_by_set, key_stats, "est_group2")
  stats     <- data.frame(
    stats[key_stats],
    original = .summarise_sets(stats_by_set, key_stats, "est_group1")$mean,
    stats[c("n_sets", "mean", "sd", "min", "max")],
    mean_diff = .summarise_sets(stats_by_set, key_stats, "diff")$mean,
    mean_rae  = .summarise_sets(stats_by_set, key_stats, "rae")$mean,
    stringsAsFactors = FALSE
  )

  max_rae <- .summarise_sets(max_rae_by_set,
                             c("subgroup_spec", "statistic", "time"),
                             "max_rae")

  # ---------------------------------------------------------------------------
  # Step 4: Report the rows that do not use all data sets
  # ---------------------------------------------------------------------------
  n_short <- sum(metrics$n_sets < length(data_list)) +
    sum(stats$n_sets < length(data_list))
  if (n_short > 0L)
    warning(sprintf(paste("%d row(s) use fewer than the %d data sets (empty",
                          "stratum or statistic not estimable). See 'n_sets'."),
                    n_short, length(data_list)), call. = FALSE)

  # ---------------------------------------------------------------------------
  # Step 5: Return the summaries and the values of each data set
  # ---------------------------------------------------------------------------
  out <- list(
    metrics        = metrics,
    stats          = stats,
    max_rae        = max_rae,
    metrics_by_set = metrics_by_set,
    stats_by_set   = stats_by_set,
    max_rae_by_set = max_rae_by_set
  )
  attr(out, "n_sets")          <- length(data_list)
  attr(out, "tau")             <- tau
  attr(out, "tau_rmst")        <- tau_rmst
  attr(out, "arm_var")         <- arm_var
  attr(out, "arm_ref")         <- res[[1L]]$arm_ref
  attr(out, "n_points")        <- res[[1L]]$n_points
  attr(out, "conf_level")      <- conf_level
  attr(out, "nauc_method_avg") <- nauc_method_avg
  attr(out, "nauc_method_int") <- nauc_method_int
  attr(out, "ks_method_avg")   <- ks_method_avg
  attr(out, "rmse_method_avg") <- rmse_method_avg
  attr(out, "time_var")        <- time_var
  attr(out, "event_var")       <- event_var
  attr(out, "label_group1")    <- label_group1
  attr(out, "label_group2")    <- label_group2

  class(out) <- "EvalMulti"
  out
}
