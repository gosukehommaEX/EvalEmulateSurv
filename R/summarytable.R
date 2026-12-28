#' Compute NAUC, K-S Distance, RMSE, and Descriptive Statistics by Subgroup
#'
#' @description
#' Computes three evaluation metrics -- NAUC, Kolmogorov-Smirnov (K-S)
#' distance, and RMSE -- together with descriptive survival statistics
#' (sample size, event count, median survival time with CI) for the
#' overall population and for each level of one or more subgroup variables.
#' Results are returned as an object of class \code{EvalMetrics}, which
#' inherits from \code{data.frame} and has a dedicated \code{print()} method
#' for formatted console output.
#'
#' @details
#' Each metric is computed by calling \code{\link{nauc}},
#' \code{\link{ksdist}}, and \code{\link{rmse}}. The overall population is
#' always the first block, followed by one block per element of
#' \code{subgroup_vars}. A stratum that is empty in one group is skipped with
#' a warning, and rows with a missing subgroup value are left out of that
#' specification.
#'
#' NAUC and K-S distance are computed over \eqn{[0, \tau]}. RMSE is always
#' computed over the full observation range of each stratum (\code{tau = NULL}
#' internally), following Lang et al. (2025).
#'
#' Descriptive statistics (sample size, events, median survival time and its
#' CI) are obtained from \code{\link{km_est}}, which implements the Greenwood
#' variance formula with a log transformation for the CI -- the same approach
#' as \code{survival::survfit} with \code{conf.type = "log"}.
#'
#' \strong{Subgroup specification via \code{subgroup_vars}:}
#'
#' Each element of \code{subgroup_vars} follows the same \code{":"} separator
#' convention as \code{\link{nauc}}, \code{\link{ksdist}}, and
#' \code{\link{rmse}}: a single column name (e.g., \code{"SEX"}) or an
#' interaction term (e.g., \code{"SEX:REGION"}). N-way interactions are
#' supported for any N.
#'
#' \strong{S3 class \code{EvalMetrics}:}
#'
#' The returned object has class \code{c("EvalMetrics", "data.frame")} and
#' can be used as a plain \code{data.frame} in all downstream operations.
#' Calling \code{print()} on it renders a formatted table grouped by
#' \code{subgroup_spec}, with descriptive statistics and metric values
#' side by side. A subset of its columns is printed as a plain
#' \code{data.frame}.
#'
#' @param data_group1      Input for group 1 (e.g., original IPD). Accepted
#'   formats: a \code{data.frame} or tibble already in memory, a character
#'   path to a \code{.csv} file, or a character path to an \code{.RData} /
#'   \code{.rda} file containing a single object. Must contain columns
#'   specified by \code{time_var}, \code{event_var}, and all variables
#'   referenced in \code{subgroup_vars}. See \code{\link{load_ipd}} for
#'   details.
#' @param data_group2      Input for group 2 (e.g., emulated IPD). Same
#'   accepted formats as \code{data_group1}.
#' @param time_var         Character. Name of the time-to-event column.
#'   Default \code{"TIME"}.
#' @param event_var        Character. Name of the event indicator column
#'   (1 = event, 0 = censored). Default \code{"EVENT"}.
#' @param tau              Numeric scalar. Truncation time \eqn{\tau} used
#'   for NAUC and K-S distance. If \code{NULL} (default), the maximum
#'   observed time across both groups is used. RMSE is always computed over
#'   the full observation range regardless of this value.
#' @param subgroup_vars    Character vector or \code{NULL}. Each element is
#'   either a single column name (e.g., \code{"SEX"}) or an interaction term
#'   using \code{":"} as separator (e.g., \code{"SEX:REGION"}). N-way
#'   interactions are supported for any N. If \code{NULL} (default), only the
#'   overall population is computed.
#' @param n_points         Positive integer. Number of evenly spaced time
#'   points used for RMSE calculation. Default \code{100L}.
#' @param conf_level       Numeric in \code{(0, 1)}. Confidence level for
#'   the median survival time CI. Default \code{0.95}. Passed to
#'   \code{\link{km_est}}.
#' @param label_group1     Character. Display label for group 1 used in the
#'   \code{print()} output. Default \code{"g1"}.
#' @param label_group2     Character. Display label for group 2 used in the
#'   \code{print()} output. Default \code{"g2"}.
#' @param nauc_method_avg  Character. Aggregation method for NAUC across
#'   strata. One of \code{"weighted"} (default, per Zhao et al. 2025) or
#'   \code{"simple"}. Passed to \code{\link{nauc}}.
#' @param ks_method_avg    Character. Aggregation method for K-S distance
#'   across strata. One of \code{"simple"} (default, per Zhao et al. 2025)
#'   or \code{"weighted"}. Passed to \code{\link{ksdist}}.
#' @param rmse_method_avg  Character. Aggregation method for RMSE across
#'   strata. One of \code{"simple"} (default) or \code{"weighted"}.
#'   Passed to \code{\link{rmse}}.
#' @param nauc_method_int  Character. How the NAUC integral is computed. One
#'   of \code{"exact"} (default) or \code{"right"}. Passed to
#'   \code{\link{nauc}}.
#'
#' @return An object of class \code{c("EvalMetrics", "data.frame")} with one
#'   row per stratum per subgroup specification. Columns:
#' \describe{
#'   \item{\code{subgroup_spec}}{Subgroup specification string, or
#'     \code{"Overall"} for the overall population block.}
#'   \item{\code{stratum}}{Level of the subgroup variable, or
#'     \code{"Overall"} for the overall population row.}
#'   \item{\code{n_group1}}{Sample size of group 1 in that stratum.}
#'   \item{\code{n_group2}}{Sample size of group 2 in that stratum.}
#'   \item{\code{events_group1}}{Number of events in group 1.}
#'   \item{\code{events_group2}}{Number of events in group 2.}
#'   \item{\code{median_group1}}{Median survival time for group 1.}
#'   \item{\code{median_ci_group1}}{CI for the median of group 1 as a
#'     character string \code{"[lower, upper]"}.}
#'   \item{\code{median_group2}}{Median survival time for group 2.}
#'   \item{\code{median_ci_group2}}{CI for the median of group 2 as a
#'     character string \code{"[lower, upper]"}.}
#'   \item{\code{nauc}}{NAUC value for that stratum.}
#'   \item{\code{ks}}{K-S distance value for that stratum.}
#'   \item{\code{t_max_gap}}{Time point at which the maximum K-S gap is
#'     achieved.}
#'   \item{\code{rmse}}{RMSE value for that stratum.}
#'   \item{\code{nauc_aggregate}}{Aggregate NAUC across strata within the
#'     subgroup specification. \code{NA} for the \code{"Overall"} block.}
#'   \item{\code{ks_aggregate}}{Aggregate K-S distance. \code{NA} for the
#'     \code{"Overall"} block.}
#'   \item{\code{rmse_aggregate}}{Aggregate RMSE. \code{NA} for the
#'     \code{"Overall"} block.}
#' }
#'
#' @references
#' Zhao, Z., Ren, Z., Zhai, G., Hu, F., Ma, W., Xie, E., and Shi, Q. (2025).
#' SynthIPD: assumption-lean synthetic individual patient data generation.
#' arXiv:2509.16466v1.
#'
#' Lang, L., Zhao, Y., Gao, Q., and Xu, Y. (2025). RESOLVE-IPD: High-Fidelity
#' Individual Patient Data Reconstruction and Uncertainty-Aware Subgroup
#' Meta-Analysis. arXiv:2511.01785. Published version: \emph{JCO Precision
#' Oncology} (2026), 10(11), e2600267, \doi{10.1200/PO-26-00267}.
#'
#' @seealso \code{\link{load_ipd}}, \code{\link{km_est}}, \code{\link{nauc}},
#'   \code{\link{ksdist}}, \code{\link{rmse}}
#'
#'
#' @examples
#' # -------------------------------------------------------------------
#' # Prepare dummy data with gen_dummy_data()
#' # -------------------------------------------------------------------
#' ipd <- gen_dummy_data(seed = 42)
#'
#' # Filter to OS endpoint and split by group
#' ipd_os  <- ipd[ipd$TYPE == "OS", ]
#' grp1_os <- ipd_os[ipd_os$GROUP == "1",    ]
#' grp2_os <- ipd_os[ipd_os$GROUP == "2", ]
#'
#' # Filter to PFS endpoint and split by group
#' ipd_pfs  <- ipd[ipd$TYPE == "PFS", ]
#' grp1_pfs <- ipd_pfs[ipd_pfs$GROUP == "1",    ]
#' grp2_pfs <- ipd_pfs[ipd_pfs$GROUP == "2", ]
#'
#' # -------------------------------------------------------------------
#' # 1. Overall only
#' # -------------------------------------------------------------------
#' res <- summarytable(
#'   data_group1  = grp1_os,
#'   data_group2  = grp2_os,
#'   time_var     = "TIME",
#'   event_var    = "EVENT",
#'   tau          = 36,
#'   label_group1 = "Original",
#'   label_group2 = "Emulated"
#' )
#' print(res)
#'
#' # -------------------------------------------------------------------
#' # 2. Overall + single subgroup: REGION, OS
#' # -------------------------------------------------------------------
#' res_region <- summarytable(
#'   data_group1   = grp1_os,
#'   data_group2   = grp2_os,
#'   time_var      = "TIME",
#'   event_var     = "EVENT",
#'   tau           = 36,
#'   subgroup_vars = "REGION",
#'   label_group1  = "Original",
#'   label_group2  = "Emulated"
#' )
#' print(res_region)
#'
#' # -------------------------------------------------------------------
#' # 3. Overall + multiple subgroup variables, OS
#' # -------------------------------------------------------------------
#' res_os <- summarytable(
#'   data_group1   = grp1_os,
#'   data_group2   = grp2_os,
#'   time_var      = "TIME",
#'   event_var     = "EVENT",
#'   tau           = 36,
#'   subgroup_vars = c("SEX", "REGION"),
#'   label_group1  = "Original",
#'   label_group2  = "Emulated"
#' )
#' print(res_os)
#'
#' # -------------------------------------------------------------------
#' # 4. Two-way interaction: SEX x REGION, OS
#' # -------------------------------------------------------------------
#' res_inter <- summarytable(
#'   data_group1   = grp1_os,
#'   data_group2   = grp2_os,
#'   time_var      = "TIME",
#'   event_var     = "EVENT",
#'   tau           = 36,
#'   subgroup_vars = "SEX:REGION",
#'   label_group1  = "Original",
#'   label_group2  = "Emulated"
#' )
#' print(res_inter)
#'
#' # -------------------------------------------------------------------
#' # 5. Mixed specification, PFS, weighted RMSE
#' # -------------------------------------------------------------------
#' res_pfs <- summarytable(
#'   data_group1      = grp1_pfs,
#'   data_group2      = grp2_pfs,
#'   time_var         = "TIME",
#'   event_var        = "EVENT",
#'   tau              = 24,
#'   subgroup_vars    = c("SEX", "REGION", "SEX:REGION"),
#'   label_group1     = "Original",
#'   label_group2     = "Emulated",
#'   rmse_method_avg  = "weighted"
#' )
#' print(res_pfs)
#'
#' # Access as a plain data.frame
#' as.data.frame(res_pfs)
#'
#' @export
summarytable <- function(data_group1,
                         data_group2,
                         time_var        = "TIME",
                         event_var       = "EVENT",
                         tau             = NULL,
                         subgroup_vars   = NULL,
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
  data_group1 <- .check_ipd(load_ipd(data_group1), time_var, event_var,
                            "data_group1")
  data_group2 <- .check_ipd(load_ipd(data_group2), time_var, event_var,
                            "data_group2")
  specs       <- .make_specs(subgroup_vars, include_overall = TRUE)
  n_points    <- .check_n_points(n_points)

  # ---------------------------------------------------------------------------
  # Step 2: Determine tau for NAUC and K-S distance
  # RMSE always uses tau = NULL (full range per Lang et al. 2025)
  # ---------------------------------------------------------------------------
  tau <- .check_tau(tau, max(data_group1[[time_var]], data_group2[[time_var]]))

  # ---------------------------------------------------------------------------
  # Internal helper: extract descriptive stats from km_est() for one stratum.
  # Returns a one-row data.frame with desc columns for both groups.
  # ---------------------------------------------------------------------------
  .desc_row <- function(d1, d2, subgroup_spec, stratum) {
    km <- km_est(d1, d2,
                 time_var   = time_var,
                 event_var  = event_var,
                 conf_level = conf_level)

    # Format CI as "[lower, upper]" with NA handled gracefully
    .fmt_ci <- function(lo, hi, dg = 2L) {
      lo_s <- if (is.na(lo)) "NA" else formatC(lo, format = "f", digits = dg)
      hi_s <- if (is.na(hi)) "NA" else formatC(hi, format = "f", digits = dg)
      sprintf("[%s, %s]", lo_s, hi_s)
    }

    data.frame(
      subgroup_spec    = subgroup_spec,
      stratum          = stratum,
      n_group1         = km$desc1$n,
      n_group2         = km$desc2$n,
      events_group1    = km$desc1$n_events,
      events_group2    = km$desc2$n_events,
      median_group1    = km$desc1$median,
      median_ci_group1 = .fmt_ci(km$desc1$ci_lower, km$desc1$ci_upper),
      median_group2    = km$desc2$median,
      median_ci_group2 = .fmt_ci(km$desc2$ci_lower, km$desc2$ci_upper),
      stringsAsFactors = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Internal helper: descriptive stats and metrics for one specification
  # ---------------------------------------------------------------------------
  .one_spec <- function(spec) {
    strata <- .split_strata(data_group1, data_group2, spec)
    empty  <- vapply(strata, function(st) nrow(st$d1) == 0L || nrow(st$d2) == 0L,
                     logical(1))
    for (s in names(strata)[empty]) {
      warning(sprintf(
        "Spec '%s', stratum '%s': empty subset in one group. Skipped.",
        spec, s
      ), call. = FALSE)
    }
    if (all(empty))
      stop(sprintf("No stratum of '%s' has data in both groups.", spec),
           call. = FALSE)

    desc_df <- do.call(rbind, lapply(names(strata)[!empty], function(s) {
      .desc_row(strata[[s]]$d1, strata[[s]]$d2, spec, s)
    }))

    # The empty-stratum warning is already given above
    subgroup_var <- if (spec == "Overall") NULL else spec
    suppressWarnings({
      res_nauc <- nauc(
        data_group1  = data_group1,     data_group2  = data_group2,
        time_var     = time_var,        event_var    = event_var,
        tau          = tau,             subgroup_var = subgroup_var,
        method_avg   = nauc_method_avg, method_int   = nauc_method_int
      )
      res_ks <- ksdist(
        data_group1  = data_group1, data_group2  = data_group2,
        time_var     = time_var,    event_var    = event_var,
        tau          = tau,         subgroup_var = subgroup_var,
        method_avg   = ks_method_avg
      )
      res_rmse <- rmse(
        data_group1  = data_group1,  data_group2 = data_group2,
        time_var     = time_var,     event_var   = event_var,
        tau          = NULL,         n_points    = n_points,
        subgroup_var = subgroup_var, method_avg  = rmse_method_avg
      )
    })

    .merge_results(
      res_nauc   = res_nauc,
      res_ks     = res_ks,
      res_rmse   = res_rmse,
      desc_df    = desc_df,
      is_overall = spec == "Overall"
    )
  }

  # ---------------------------------------------------------------------------
  # Step 3: Compute all blocks, combine them, and order the columns
  # ---------------------------------------------------------------------------
  out <- do.call(rbind, lapply(specs, .one_spec))
  rownames(out) <- NULL

  col_order <- c("subgroup_spec", "stratum",
                 "n_group1", "n_group2",
                 "events_group1", "events_group2",
                 "median_group1", "median_ci_group1",
                 "median_group2", "median_ci_group2",
                 "nauc", "ks", "t_max_gap", "rmse",
                 "nauc_aggregate", "ks_aggregate", "rmse_aggregate")
  out <- out[, col_order]

  # ---------------------------------------------------------------------------
  # Step 4: Attach metadata and S3 class
  # ---------------------------------------------------------------------------
  attr(out, "tau")             <- tau
  attr(out, "nauc_method_avg") <- nauc_method_avg
  attr(out, "nauc_method_int") <- nauc_method_int
  attr(out, "ks_method_avg")   <- ks_method_avg
  attr(out, "rmse_method_avg") <- rmse_method_avg
  attr(out, "n_points")        <- n_points
  attr(out, "conf_level")      <- conf_level
  attr(out, "time_var")        <- time_var
  attr(out, "event_var")       <- event_var
  attr(out, "label_group1")    <- label_group1
  attr(out, "label_group2")    <- label_group2

  class(out) <- c("EvalMetrics", "data.frame")
  out
}
