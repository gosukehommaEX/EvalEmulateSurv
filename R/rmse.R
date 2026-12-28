#' Root Mean Square Error (RMSE) Between Two KM Estimates
#'
#' @description
#' Computes the Root Mean Square Error (RMSE) between two Kaplan-Meier
#' survival curves as defined in Lang et al. (2025, RESOLVE-IPD) and
#' Zhang et al. (2024, SurvdigitizeR). The RMSE measures the average
#' discrepancy between the estimated survival probabilities of group 1
#' (ground truth) and group 2 (emulated data) at 100 evenly spaced time
#' points from 0 to the maximum observation time. KM estimation is
#' performed internally via \code{\link{km_est}}. Input data can be
#' supplied as a \code{data.frame}, tibble, path to a \code{.csv} file,
#' or path to an \code{.RData} / \code{.rda} file containing a single
#' object, via \code{\link{load_ipd}}. For \code{.RData} files containing
#' multiple objects, call \code{\link{load_ipd}} explicitly with the
#' \code{rdata_object} argument before passing the result here.
#'
#' @details
#' When \code{tau = NULL} (default), the upper limit of the evaluation grid
#' is determined per stratum from the subsetted data: each stratum uses
#' its own maximum observed time. This ensures that the per-stratum RMSE
#' returned here is consistent with the value displayed in the corresponding
#' \code{kmplot()} panel, which receives only the stratum-subset data.
#' When \code{tau} is explicitly specified, the same value is used for all
#' strata.
#'
#' Let \eqn{t_1, \ldots, t_{100}} be 100 evenly spaced time points from
#' \eqn{0} to \eqn{\tau}. The RMSE for a single stratum is:
#'
#' \deqn{
#'   \mathrm{RMSE} =
#'   \sqrt{\frac{1}{100} \sum_{k=1}^{100}
#'   \left( \hat{S}(t_k) - \tilde{S}(t_k) \right)^2}
#' }
#'
#' where \eqn{\hat{S}(t_k)} is the KM estimate from group 1 (ground truth)
#' and \eqn{\tilde{S}(t_k)} is the KM estimate from group 2 (emulated data)
#' at time \eqn{t_k}. Survival probabilities are obtained by evaluating the
#' KM step function at each evaluation point.
#'
#' When \code{subgroup_var} is specified, the aggregate across strata is
#' controlled by \code{method_avg}:
#'
#' \strong{Simple average} (\code{method_avg = "simple"}, default):
#' \deqn{
#'   \mathrm{RMSE}_{\mathrm{avg}} :=
#'   \frac{1}{K} \sum_{x=1}^{K} \mathrm{RMSE}_x
#' }
#'
#' \strong{Weighted average} (\code{method_avg = "weighted"}):
#' \deqn{
#'   \mathrm{RMSE}_{\mathrm{wtd}} :=
#'   \sum_{x=1}^{K} \frac{n_x}{n} \mathrm{RMSE}_x
#' }
#'
#' Note: Lang et al. (2025) defines RMSE for individual strata only and
#' does not specify an aggregation method across strata. The default
#' \code{"simple"} average is used for consistency with
#' \code{\link{ksdist}}.
#'
#' \strong{Subgroup specification via \code{subgroup_var}:}
#'
#' \code{subgroup_var} accepts a character vector where each element is
#' either a single column name or an interaction term written with
#' \code{":"} as separator. The function processes each element
#' independently and stacks all results into a single \code{by_stratum}
#' data frame. The \code{subgroup_spec} column in the output identifies
#' which specification produced each row.
#'
#' \itemize{
#'   \item \code{"SEX"} -- per-stratum results for each level of SEX.
#'   \item \code{"SEX:REGION"} -- per-stratum results for each combination
#'     of SEX and REGION (2 x 3 = 6 strata for the default dummy data).
#'   \item \code{c("SEX", "REGION", "SEX:REGION")} -- all three sets of
#'     results combined in one call.
#'   \item \code{"SEX:REGION:EXTRA"} -- three-way (N-way) interaction;
#'     any number of variables joined by \code{":"} is supported.
#' }
#'
#' When \code{include_overall = TRUE}, the overall population result
#' (i.e., \code{subgroup_spec = "Overall"}) is prepended to \code{by_stratum}
#' and \code{aggregate} regardless of what \code{subgroup_var} specifies.
#' When \code{subgroup_var = NULL}, \code{include_overall} is ignored because
#' the overall result is the only result returned.
#'
#' Rows with a missing subgroup value are left out of that specification. A
#' stratum that is empty in one group gets \code{NA} with a warning and is
#' left out of the aggregate.
#'
#' When \code{tau} exceeds the last observed time of a group, the last KM
#' estimate of that group is carried forward up to \code{tau}.
#'
#' @param data_group1  Input for group 1 (e.g., original IPD, treated as
#'   ground truth). Accepted formats: a \code{data.frame} or tibble already
#'   in memory, a character path to a \code{.csv} file, or a character path
#'   to an \code{.RData} / \code{.rda} file containing a single object.
#'   Must contain columns specified by \code{time_var}, \code{event_var},
#'   and all variables referenced in \code{subgroup_var}.
#'   See \code{\link{load_ipd}} for details.
#' @param data_group2  Input for group 2 (e.g., emulated IPD). Same accepted
#'   formats as \code{data_group1}.
#' @param time_var     Character. Name of the time-to-event column.
#'   Default \code{"TIME"}.
#' @param event_var    Character. Name of the event indicator column
#'   (1 = event, 0 = censored). Default \code{"EVENT"}.
#' @param tau          Numeric scalar. Upper limit of the evaluation grid.
#'   The \code{n_points} time points are spaced evenly from 0 to \code{tau}.
#'   If \code{NULL} (default), the maximum observed time within each stratum
#'   is used, which corresponds to the definition in Lang et al. (2025).
#' @param n_points     Positive integer. Number of evenly spaced time points
#'   used for RMSE calculation. Default \code{100L}.
#' @param subgroup_var Character vector or \code{NULL}. Each element is
#'   either a single column name (e.g., \code{"SEX"}) or an interaction
#'   term using \code{":"} as separator (e.g., \code{"SEX:REGION"}).
#'   N-way interactions (e.g., \code{"SEX:REGION:VAR3"}) are supported
#'   for any N. Multiple elements are processed independently and their
#'   results are combined. If \code{NULL} (default), RMSE is computed for
#'   the overall population only.
#' @param method_avg   Character. Method for aggregating per-stratum RMSE
#'   values. One of \code{"simple"} (unweighted average, default) or
#'   \code{"weighted"} (sample-size-weighted average). Ignored when
#'   \code{subgroup_var = NULL}.
#' @param include_overall Logical. If \code{TRUE}, the overall population
#'   result (\code{subgroup_spec = "Overall"}) is prepended to the output
#'   in addition to the subgroup results. Ignored when
#'   \code{subgroup_var = NULL} (overall is always returned in that case).
#'   Default \code{FALSE}.
#'
#' @return A named list with the following components:
#' \describe{
#'   \item{\code{by_stratum}}{A \code{data.frame} with columns
#'     \code{subgroup_spec} (the element of \code{subgroup_var} that
#'     produced this row, or \code{"Overall"}),
#'     \code{stratum} (stratum label within that specification),
#'     \code{n_group1}, \code{n_group2}, \code{n_total}, and
#'     \code{rmse}.}
#'   \item{\code{aggregate}}{A \code{data.frame} with columns
#'     \code{subgroup_spec} and \code{rmse_aggregate}, giving one aggregate
#'     value per element of \code{subgroup_var} (or a single row with
#'     \code{subgroup_spec = "Overall"} when \code{subgroup_var = NULL}).
#'     When \code{include_overall = TRUE}, the overall row is prepended.}
#'   \item{\code{method_avg}}{The aggregation method used.}
#'   \item{\code{tau_input}}{The user-supplied \code{tau} value
#'     (\code{NULL} when per-stratum maximum observation time was used).}
#'   \item{\code{n_points}}{The number of evenly spaced time points used.}
#' }
#'
#' @references
#' Lang, L., Zhao, Y., Gao, Q., and Xu, Y. (2025). RESOLVE-IPD: High-Fidelity
#' Individual Patient Data Reconstruction and Uncertainty-Aware Subgroup
#' Meta-Analysis. arXiv:2511.01785. Published version: \emph{JCO Precision
#' Oncology} (2026), 10(11), e2600267, \doi{10.1200/PO-26-00267}.
#'
#' Zhang, J. Z., Rios, J. D., Pechlivanoglou, T., et al. (2024).
#' SurvdigitizeR: an algorithm for automated survival curve digitization.
#' BMC Medical Research Methodology, 24, 147.
#'
#' @seealso \code{\link{load_ipd}}, \code{\link{km_est}},
#'   \code{\link{nauc}}, \code{\link{ksdist}}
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
#' # 1. Overall population only (subgroup_var = NULL)
#' # -------------------------------------------------------------------
#' res_overall <- rmse(
#'   data_group1 = grp1_os,
#'   data_group2 = grp2_os,
#'   time_var    = "TIME",
#'   event_var   = "EVENT"
#' )
#' res_overall$by_stratum
#' res_overall$aggregate
#'
#' # -------------------------------------------------------------------
#' # 2. Overall population, OS with tau specified
#' # -------------------------------------------------------------------
#' res_tau <- rmse(
#'   data_group1 = grp1_os,
#'   data_group2 = grp2_os,
#'   time_var    = "TIME",
#'   event_var   = "EVENT",
#'   tau         = 36
#' )
#' res_tau$by_stratum
#'
#' # -------------------------------------------------------------------
#' # 3. Single subgroup: REGION, OS (simple average, default)
#' # -------------------------------------------------------------------
#' res_region <- rmse(
#'   data_group1  = grp1_os,
#'   data_group2  = grp2_os,
#'   time_var     = "TIME",
#'   event_var    = "EVENT",
#'   tau          = 36,
#'   subgroup_var = "REGION"
#' )
#' res_region$by_stratum
#' res_region$aggregate
#'
#' # -------------------------------------------------------------------
#' # 4. REGION with include_overall = TRUE
#' # -------------------------------------------------------------------
#' res_region_ov <- rmse(
#'   data_group1     = grp1_os,
#'   data_group2     = grp2_os,
#'   time_var        = "TIME",
#'   event_var       = "EVENT",
#'   tau             = 36,
#'   subgroup_var    = "REGION",
#'   include_overall = TRUE
#' )
#' res_region_ov$by_stratum
#' res_region_ov$aggregate
#'
#' # -------------------------------------------------------------------
#' # 5. Two-way interaction: SEX x REGION (2 x 3 = 6 strata), OS
#' # -------------------------------------------------------------------
#' res_interaction <- rmse(
#'   data_group1  = grp1_os,
#'   data_group2  = grp2_os,
#'   time_var     = "TIME",
#'   event_var    = "EVENT",
#'   tau          = 36,
#'   subgroup_var = "SEX:REGION"
#' )
#' res_interaction$by_stratum
#' res_interaction$aggregate
#'
#' # -------------------------------------------------------------------
#' # 6. Mixed: SEX, REGION, SEX x REGION, with Overall prepended
#' # -------------------------------------------------------------------
#' res_mixed <- rmse(
#'   data_group1     = grp1_os,
#'   data_group2     = grp2_os,
#'   time_var        = "TIME",
#'   event_var       = "EVENT",
#'   tau             = 36,
#'   subgroup_var    = c("SEX", "REGION", "SEX:REGION"),
#'   include_overall = TRUE
#' )
#' res_mixed$by_stratum
#' res_mixed$aggregate
#'
#' # -------------------------------------------------------------------
#' # 7. Single subgroup: SEX, PFS (weighted average)
#' # -------------------------------------------------------------------
#' res_sex_wtd <- rmse(
#'   data_group1  = grp1_pfs,
#'   data_group2  = grp2_pfs,
#'   time_var     = "TIME",
#'   event_var    = "EVENT",
#'   tau          = 24,
#'   subgroup_var = "SEX",
#'   method_avg   = "weighted"
#' )
#' res_sex_wtd$aggregate
#'
#' # -------------------------------------------------------------------
#' # 8. CSV file input via load_ipd()
#' # -------------------------------------------------------------------
#' tmp1 <- tempfile(fileext = ".csv")
#' tmp2 <- tempfile(fileext = ".csv")
#' write.csv(grp1_os, tmp1, row.names = FALSE)
#' write.csv(grp2_os, tmp2, row.names = FALSE)
#' res_csv <- rmse(
#'   data_group1 = tmp1,
#'   data_group2 = tmp2,
#'   time_var    = "TIME",
#'   event_var   = "EVENT",
#'   tau         = 36
#' )
#' res_csv$aggregate
#' unlink(c(tmp1, tmp2))
#'
#' # -------------------------------------------------------------------
#' # 9. RData file (multiple objects): use load_ipd() explicitly
#' # -------------------------------------------------------------------
#' tmp_multi <- tempfile(fileext = ".RData")
#' save(grp1_os, grp2_os, file = tmp_multi)
#' d1 <- load_ipd(tmp_multi, rdata_object = "grp1_os")
#' d2 <- load_ipd(tmp_multi, rdata_object = "grp2_os")
#' res_multi <- rmse(
#'   data_group1 = d1,
#'   data_group2 = d2,
#'   time_var    = "TIME",
#'   event_var   = "EVENT",
#'   tau         = 36
#' )
#' res_multi$aggregate
#' unlink(tmp_multi)
#'
#' @export
rmse <- function(data_group1,
                 data_group2,
                 time_var        = "TIME",
                 event_var       = "EVENT",
                 tau             = NULL,
                 n_points        = 100L,
                 subgroup_var    = NULL,
                 method_avg      = c("simple", "weighted"),
                 include_overall = FALSE) {

  method_avg <- match.arg(method_avg)

  # ---------------------------------------------------------------------------
  # Step 1: Load and validate the input
  # ---------------------------------------------------------------------------
  data_group1 <- .check_ipd(load_ipd(data_group1), time_var, event_var,
                            "data_group1")
  data_group2 <- .check_ipd(load_ipd(data_group2), time_var, event_var,
                            "data_group2")
  specs       <- .make_specs(subgroup_var, include_overall)
  n_points    <- .check_n_points(n_points)
  if (!is.null(tau))
    .check_tau(tau, max(data_group1[[time_var]], data_group2[[time_var]]))

  # ---------------------------------------------------------------------------
  # Internal helper: RMSE for one stratum
  #
  # When tau = NULL, the maximum observed time within the stratum is used so
  # that each stratum is evaluated over its own full observation range.
  # ---------------------------------------------------------------------------
  .rmse_one <- function(d1, d2) {
    tau_s  <- if (is.null(tau)) max(d1[[time_var]], d2[[time_var]]) else tau
    km1    <- .km_stepfun(d1[[time_var]], d1[[event_var]], tau_s)
    km2    <- .km_stepfun(d2[[time_var]], d2[[event_var]], tau_s)
    t_eval <- seq(0, tau_s, length.out = n_points)
    c(rmse = sqrt(mean((.km_eval(km1, t_eval) - .km_eval(km2, t_eval))^2)))
  }

  # ---------------------------------------------------------------------------
  # Step 2: Compute the metric per stratum and one aggregate per specification
  # ---------------------------------------------------------------------------
  by_stratum <- .metric_by_stratum(data_group1, data_group2, specs,
                                   metric_fun   = .rmse_one,
                                   metric_names = "rmse",
                                   metric_label = "RMSE")

  list(
    by_stratum = by_stratum,
    aggregate  = .aggregate_strata(by_stratum, "rmse", method_avg),
    method_avg = method_avg,
    tau_input  = tau,
    n_points   = n_points
  )
}
