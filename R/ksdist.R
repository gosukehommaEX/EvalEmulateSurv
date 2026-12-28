#' Kolmogorov-Smirnov Distance Between Two KM Estimates
#'
#' @description
#' Computes the Kolmogorov-Smirnov (K-S) distance as defined in Definition 2
#' of Zhao et al. (2025, SynthIPD). The K-S distance measures the single
#' largest vertical gap between two Kaplan-Meier survival curves over
#' \eqn{[0, \tau]}. KM estimation is performed internally via
#' \code{\link{km_est}}. Input data can be supplied as a \code{data.frame},
#' tibble, path to a \code{.csv} file, or path to an \code{.RData} /
#' \code{.rda} file containing a single object, via \code{\link{load_ipd}}.
#' For \code{.RData} files containing multiple objects, call
#' \code{\link{load_ipd}} explicitly with the \code{rdata_object} argument
#' before passing the result here.
#'
#' @details
#' The K-S distance for a single stratum is estimated using the discrete
#' estimator. Let the distinct, ordered event times up to \eqn{\tau} across
#' both groups be \eqn{0 = t_{(0)} \le \cdots \le t_{(q)} \le \tau}. Then:
#'
#' \deqn{
#'   \widehat{KS}(\tilde{d}_n \mid d_n) :=
#'   \max_{0 \le j \le q}
#'   \left| \hat{S}(t_{(j)}) - \tilde{S}(t_{(j)}) \right|
#' }
#' Because both curves are step functions, this maximum equals the supremum
#' over \eqn{[0, \tau]}.
#'
#' When \code{subgroup_var} is specified, the aggregate across strata is
#' controlled by \code{method_avg}:
#'
#' \strong{Simple average} (\code{method_avg = "simple"}, default,
#' per Zhao et al. 2025):
#' \deqn{
#'   \widehat{KS}_{\mathrm{avg}} :=
#'   \frac{1}{K} \sum_{x=1}^{K} \widehat{KS}_x
#' }
#'
#' \strong{Weighted average} (\code{method_avg = "weighted"}):
#' \deqn{
#'   \widehat{KS}_{\mathrm{wtd}} :=
#'   \sum_{x=1}^{K} \frac{n_x}{n} \widehat{KS}_x
#' }
#'
#' Note that Zhao et al. (2025) defines the K-S distance aggregate as a
#' simple average because the K-S distance measures the worst-case scenario
#' and each stratum is considered equally important.
#'
#' The time point at which the maximum gap is achieved is also returned for
#' each stratum, which is useful for annotating KM plots.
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
#' @param data_group1  Input for group 1 (e.g., original IPD). Accepted
#'   formats: a \code{data.frame} or tibble already in memory, a character
#'   path to a \code{.csv} file, or a character path to an \code{.RData} /
#'   \code{.rda} file containing a single object. Must contain columns
#'   specified by \code{time_var}, \code{event_var}, and all variables
#'   referenced in \code{subgroup_var}. See \code{\link{load_ipd}} for
#'   details.
#' @param data_group2  Input for group 2 (e.g., emulated IPD). Same accepted
#'   formats as \code{data_group1}.
#' @param time_var     Character. Name of the time-to-event column.
#'   Default \code{"TIME"}.
#' @param event_var    Character. Name of the event indicator column
#'   (1 = event, 0 = censored). Default \code{"EVENT"}.
#' @param tau          Numeric scalar. Truncation time \eqn{\tau}. The K-S
#'   distance is computed over \eqn{[0, \tau]}. If \code{NULL} (default),
#'   the maximum observed time across both groups is used.
#' @param subgroup_var Character vector or \code{NULL}. Each element is
#'   either a single column name (e.g., \code{"SEX"}) or an interaction
#'   term using \code{":"} as separator (e.g., \code{"SEX:REGION"}).
#'   N-way interactions (e.g., \code{"SEX:REGION:VAR3"}) are supported
#'   for any N. Multiple elements are processed independently and their
#'   results are combined. If \code{NULL} (default), the K-S distance is
#'   computed for the overall population only.
#' @param method_avg   Character. Method for aggregating per-stratum K-S
#'   distance values. One of \code{"simple"} (unweighted average, default,
#'   per Zhao et al. 2025) or \code{"weighted"} (sample-size-weighted
#'   average). Ignored when \code{subgroup_var = NULL}.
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
#'     \code{n_group1}, \code{n_group2}, \code{n_total},
#'     \code{ks} (K-S distance), and
#'     \code{t_max_gap} (first time point achieving the maximum gap;
#'     \code{NA} when the two curves are identical).}
#'   \item{\code{aggregate}}{A \code{data.frame} with columns
#'     \code{subgroup_spec} and \code{ks_aggregate}, giving one aggregate
#'     value per element of \code{subgroup_var} (or a single row with
#'     \code{subgroup_spec = "Overall"} when \code{subgroup_var = NULL}).
#'     When \code{include_overall = TRUE}, the overall row is prepended.}
#'   \item{\code{method_avg}}{The aggregation method used.}
#'   \item{\code{tau}}{The truncation time actually used.}
#' }
#'
#' @references
#' Zhao, Z., Ren, Z., Zhai, G., Hu, F., Ma, W., Xie, E., and Shi, Q. (2025).
#' SynthIPD: assumption-lean synthetic individual patient data generation.
#' arXiv:2509.16466v1.
#'
#' @seealso \code{\link{load_ipd}}, \code{\link{km_est}},
#'   \code{\link{nauc}}, \code{\link{rmse}}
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
#' res_overall <- ksdist(
#'   data_group1 = grp1_os,
#'   data_group2 = grp2_os,
#'   time_var    = "TIME",
#'   event_var   = "EVENT",
#'   tau         = 36
#' )
#' res_overall$by_stratum
#' res_overall$aggregate
#'
#' # -------------------------------------------------------------------
#' # 2. Single subgroup: REGION, OS (simple average, default)
#' # -------------------------------------------------------------------
#' res_region <- ksdist(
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
#' # 3. REGION with include_overall = TRUE
#' # -------------------------------------------------------------------
#' res_region_ov <- ksdist(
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
#' # 4. Two-way interaction: SEX x REGION (2 x 3 = 6 strata), OS
#' # -------------------------------------------------------------------
#' res_interaction <- ksdist(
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
#' # 5. Mixed: SEX, REGION, SEX x REGION, with Overall prepended
#' # -------------------------------------------------------------------
#' res_mixed <- ksdist(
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
#' # 6. Single subgroup: SEX, PFS (weighted average)
#' # -------------------------------------------------------------------
#' res_sex_pfs <- ksdist(
#'   data_group1  = grp1_pfs,
#'   data_group2  = grp2_pfs,
#'   time_var     = "TIME",
#'   event_var    = "EVENT",
#'   tau          = 24,
#'   subgroup_var = "SEX",
#'   method_avg   = "weighted"
#' )
#' res_sex_pfs$by_stratum
#'
#' # -------------------------------------------------------------------
#' # 7. CSV file input via load_ipd()
#' # -------------------------------------------------------------------
#' tmp1 <- tempfile(fileext = ".csv")
#' tmp2 <- tempfile(fileext = ".csv")
#' write.csv(grp1_os, tmp1, row.names = FALSE)
#' write.csv(grp2_os, tmp2, row.names = FALSE)
#' res_csv <- ksdist(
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
#' # 8. RData file (multiple objects): use load_ipd() explicitly
#' # -------------------------------------------------------------------
#' tmp_multi <- tempfile(fileext = ".RData")
#' save(grp1_os, grp2_os, file = tmp_multi)
#' d1 <- load_ipd(tmp_multi, rdata_object = "grp1_os")
#' d2 <- load_ipd(tmp_multi, rdata_object = "grp2_os")
#' res_multi <- ksdist(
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
ksdist <- function(data_group1,
                   data_group2,
                   time_var        = "TIME",
                   event_var       = "EVENT",
                   tau             = NULL,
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

  # tau is determined from the overall data (before subsetting)
  tau <- .check_tau(tau, max(data_group1[[time_var]], data_group2[[time_var]]))

  # ---------------------------------------------------------------------------
  # Internal helper: K-S distance and the time of the maximum gap for one
  # stratum. t = 0 is included because events can occur at time 0.
  # ---------------------------------------------------------------------------
  .ks_one <- function(d1, d2) {
    km1      <- .km_stepfun(d1[[time_var]], d1[[event_var]], tau)
    km2      <- .km_stepfun(d2[[time_var]], d2[[event_var]], tau)
    t_eval   <- sort(unique(c(km1$time, km2$time)))
    abs_diff <- abs(.km_eval(km1, t_eval) - .km_eval(km2, t_eval))
    ks       <- max(abs_diff)
    # Tolerance: gaps that are equal in exact arithmetic can differ by a
    # rounding error, and the first of them is reported
    tol      <- sqrt(.Machine$double.eps)
    c(ks        = ks,
      t_max_gap = if (ks > tol) t_eval[which(abs_diff > ks - tol)[1L]] else NA)
  }

  # ---------------------------------------------------------------------------
  # Step 2: Compute the metric per stratum and one aggregate per specification
  # ---------------------------------------------------------------------------
  by_stratum <- .metric_by_stratum(data_group1, data_group2, specs,
                                   metric_fun   = .ks_one,
                                   metric_names = c("ks", "t_max_gap"),
                                   metric_label = "KS")

  list(
    by_stratum = by_stratum,
    aggregate  = .aggregate_strata(by_stratum, "ks", method_avg),
    method_avg = method_avg,
    tau        = tau
  )
}
