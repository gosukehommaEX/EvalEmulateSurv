#' Normalised Area Under the Curve (NAUC) Between Two KM Estimates
#'
#' @description
#' Computes the Normalised Area Under the Curve (NAUC) as defined in
#' Definition 1 of Zhao et al. (2025, SynthIPD). The NAUC measures the
#' averaged discrepancy between two Kaplan-Meier survival curves over
#' \eqn{[0, \tau]}. KM estimation is performed internally via
#' \code{\link{km_est}}. Input data can be supplied as a \code{data.frame},
#' tibble, path to a \code{.csv} file, or path to an \code{.RData} /
#' \code{.rda} file containing a single object, via \code{\link{load_ipd}}.
#' For \code{.RData} files containing multiple objects, call
#' \code{\link{load_ipd}} explicitly with the \code{rdata_object} argument
#' before passing the result here.
#'
#' @details
#' The NAUC for a single stratum is
#' \deqn{
#'   \mathrm{NAUC}(\tilde{d}_n \mid d_n) :=
#'   \frac{1}{\tau} \int_0^{\tau}
#'   \left| \hat{S}(t) - \tilde{S}(t) \right| dt .
#' }
#'
#' Let \eqn{0 = t_{(0)} < \cdots < t_{(q)} = \tau} be 0, the distinct event
#' times of both groups up to \eqn{\tau}, and \eqn{\tau} itself, with
#' \eqn{\delta_j = t_{(j)} - t_{(j-1)}}. The integral is computed according to
#' \code{method_int}:
#'
#' \strong{Exact integral} (\code{method_int = "exact"}, default). Both KM
#' curves are constant on \eqn{[t_{(j-1)}, t_{(j)})}, so the integral equals
#' the finite sum
#' \deqn{
#'   \frac{1}{\tau} \sum_{j=1}^{q} \delta_j
#'   \left| \hat{S}(t_{(j-1)}) - \tilde{S}(t_{(j-1)}) \right| .
#' }
#' This is the area shaded by \code{\link{kmplot}} divided by \eqn{\tau}.
#'
#' \strong{Right-endpoint sum} (\code{method_int = "right"}). The discrete
#' estimator printed in Zhao et al. (2025) evaluates the curves at the right
#' end of each interval:
#' \deqn{
#'   \frac{1}{\tau} \sum_{j=1}^{q} \delta_j
#'   \left| \hat{S}(t_{(j)}) - \tilde{S}(t_{(j)}) \right| .
#' }
#' It assigns the gap that opens at \eqn{t_{(j)}} to the interval before
#' \eqn{t_{(j)}}. The two versions get closer as the number of events
#' increases, but the right-endpoint sum can be several times the exact
#' integral when the two curves are close to each other and the sample size is
#' small. It is kept to reproduce results obtained with version 0.1.0.
#'
#' When \code{subgroup_var} is specified, the aggregate across strata is
#' controlled by \code{method_avg}:
#'
#' \strong{Weighted average} (\code{method_avg = "weighted"}, default,
#' per Zhao et al. 2025):
#' \deqn{
#'   \widehat{\mathrm{NAUC}}_{\mathrm{wtd}} :=
#'   \sum_{x=1}^{K} \frac{n_x}{n} \widehat{\mathrm{NAUC}}_x
#' }
#'
#' \strong{Simple average} (\code{method_avg = "simple"}):
#' \deqn{
#'   \widehat{\mathrm{NAUC}}_{\mathrm{avg}} :=
#'   \frac{1}{K} \sum_{x=1}^{K} \widehat{\mathrm{NAUC}}_x
#' }
#'
#' where \eqn{n_x} is the total number of observations in stratum \eqn{x}
#' across both groups and \eqn{n} is the grand total.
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
#' @param tau          Numeric scalar. Truncation time \eqn{\tau}. The NAUC
#'   is computed over \eqn{[0, \tau]}. If \code{NULL} (default), the
#'   maximum observed time across both groups is used.
#' @param subgroup_var Character vector or \code{NULL}. Each element is
#'   either a single column name (e.g., \code{"SEX"}) or an interaction
#'   term using \code{":"} as separator (e.g., \code{"SEX:REGION"}).
#'   N-way interactions (e.g., \code{"SEX:REGION:VAR3"}) are supported
#'   for any N. Multiple elements are processed independently and their
#'   results are combined. If \code{NULL} (default), NAUC is computed for
#'   the overall population only.
#' @param method_avg   Character. Method for aggregating per-stratum NAUC
#'   values. One of \code{"weighted"} (sample-size-weighted average,
#'   default, per Zhao et al. 2025) or \code{"simple"} (unweighted
#'   average). Ignored when \code{subgroup_var = NULL}.
#' @param include_overall Logical. If \code{TRUE}, the overall population
#'   result (\code{subgroup_spec = "Overall"}) is prepended to the output
#'   in addition to the subgroup results. Ignored when
#'   \code{subgroup_var = NULL} (overall is always returned in that case).
#'   Default \code{FALSE}.
#' @param method_int   Character. How the integral is computed. One of
#'   \code{"exact"} (exact integral of the step functions, default) or
#'   \code{"right"} (right-endpoint sum of Zhao et al. 2025).
#'
#' @return A named list with the following components:
#' \describe{
#'   \item{\code{by_stratum}}{A \code{data.frame} with columns
#'     \code{subgroup_spec} (the element of \code{subgroup_var} that
#'     produced this row, or \code{"Overall"}),
#'     \code{stratum} (stratum label within that specification),
#'     \code{n_group1}, \code{n_group2}, \code{n_total}, and
#'     \code{nauc}.}
#'   \item{\code{aggregate}}{A \code{data.frame} with columns
#'     \code{subgroup_spec} and \code{nauc_aggregate}, giving one
#'     aggregate value per element of \code{subgroup_var} (or a single
#'     row with \code{subgroup_spec = "Overall"} when
#'     \code{subgroup_var = NULL}). When \code{include_overall = TRUE},
#'     the overall row is prepended.}
#'   \item{\code{method_avg}}{The aggregation method used.}
#'   \item{\code{method_int}}{The integration method used.}
#'   \item{\code{tau}}{The truncation time actually used.}
#' }
#'
#' @references
#' Zhao, Z., Ren, Z., Zhai, G., Hu, F., Ma, W., Xie, E., and Shi, Q. (2025).
#' SynthIPD: assumption-lean synthetic individual patient data generation.
#' arXiv:2509.16466v1.
#'
#' @seealso \code{\link{load_ipd}}, \code{\link{km_est}},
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
#' # 1. Overall population only (subgroup_var = NULL)
#' # -------------------------------------------------------------------
#' res_overall <- nauc(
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
#' # 2. Single subgroup: REGION, OS (weighted average, default)
#' # -------------------------------------------------------------------
#' res_region <- nauc(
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
#' res_region_ov <- nauc(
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
#' res_interaction <- nauc(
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
#' res_mixed <- nauc(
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
#' # 6. Single subgroup: SEX, PFS (simple average)
#' # -------------------------------------------------------------------
#' res_sex_pfs <- nauc(
#'   data_group1  = grp1_pfs,
#'   data_group2  = grp2_pfs,
#'   time_var     = "TIME",
#'   event_var    = "EVENT",
#'   tau          = 24,
#'   subgroup_var = "SEX",
#'   method_avg   = "simple"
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
#' res_csv <- nauc(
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
#' res_multi <- nauc(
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
nauc <- function(data_group1,
                 data_group2,
                 time_var        = "TIME",
                 event_var       = "EVENT",
                 tau             = NULL,
                 subgroup_var    = NULL,
                 method_avg      = c("weighted", "simple"),
                 include_overall = FALSE,
                 method_int      = c("exact", "right")) {

  method_avg <- match.arg(method_avg)
  method_int <- match.arg(method_int)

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
  # Internal helper: NAUC for one stratum
  # ---------------------------------------------------------------------------
  .nauc_one <- function(d1, d2) {
    km1    <- .km_stepfun(d1[[time_var]], d1[[event_var]], tau)
    km2    <- .km_stepfun(d2[[time_var]], d2[[event_var]], tau)
    breaks <- sort(unique(c(km1$time, km2$time, tau)))
    # Left ends give the exact integral of the right-continuous KM curves
    t_eval <- if (method_int == "exact") breaks[-length(breaks)] else breaks[-1L]
    c(nauc = sum(diff(breaks) *
                   abs(.km_eval(km1, t_eval) - .km_eval(km2, t_eval))) / tau)
  }

  # ---------------------------------------------------------------------------
  # Step 2: Compute the metric per stratum and one aggregate per specification
  # ---------------------------------------------------------------------------
  by_stratum <- .metric_by_stratum(data_group1, data_group2, specs,
                                   metric_fun   = .nauc_one,
                                   metric_names = "nauc",
                                   metric_label = "NAUC")

  list(
    by_stratum = by_stratum,
    aggregate  = .aggregate_strata(by_stratum, "nauc", method_avg),
    method_avg = method_avg,
    method_int = method_int,
    tau        = tau
  )
}
