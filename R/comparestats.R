#' Compare Summary Statistics between Two IPD Data Sets
#'
#' @description
#' Computes the median survival time, the survival probability at given times,
#' the restricted mean survival time (RMST), and the hazard ratio between
#' treatment arms in two data sets (e.g., original and emulated IPD), and
#' reports the difference and the relative absolute error of each statistic.
#' The comparison is made for the overall population and for each level of one
#' or more subgroup variables.
#'
#' @details
#' \strong{Statistics:}
#' \itemize{
#'   \item Median survival time, with the CI of \code{\link{km_est}}.
#'   \item Survival probability S(t) at each element of \code{times}, with the
#'     Greenwood variance and a log-transformed CI, as in
#'     \code{survival::survfit} with \code{conf.type = "log"}.
#'   \item RMST, the area under the KM curve up to \code{tau_rmst}, with a
#'     normal CI. The standard error is that of the restricted mean of
#'     \code{survival::survfit}.
#'   \item Hazard ratio of each arm versus \code{arm_ref} when \code{arm_var}
#'     is given, from \code{survival::coxph()} with the arm as the only
#'     covariate, the Efron method for ties, and a Wald CI.
#' }
#' When \code{arm_var} is given, the first three statistics are computed for
#' each arm. Otherwise they are computed for all patients of the data set, and
#' no hazard ratio is given.
#'
#' \strong{Relative absolute error (RAE):}
#'
#' With \eqn{g_1} and \eqn{g_2} the values of a statistic in groups 1 and 2,
#' the RAE is \eqn{|g_1 - g_2| / |g_1|}. The column \code{rae_max} is the
#' largest RAE among the estimate and its two confidence limits, and the
#' attribute \code{max_rae} is the maximum of \code{rae_max} over the strata
#' and arms of a specification. For the median and the hazard ratio these are
#' the losses of Equations (1) and (2) of Zhao et al. (2025).
#'
#' \strong{Values that are not estimable:}
#'
#' S(t) and the RMST are \code{NA} when \code{t} or \code{tau_rmst} is beyond
#' the last observed time and the KM curve has not reached 0. The hazard ratio
#' is \code{NA} when the partial likelihood has no finite maximum (e.g., no
#' event in one arm). Values that are \code{NA} in either group (e.g., an
#' upper limit of the median that is not reached) and values that are 0 in
#' group 1 are left out of \code{rae_max}.
#'
#' A stratum or an arm that is empty in one group is skipped with a warning,
#' and rows with a missing subgroup or arm value are left out.
#'
#' @param data_group1   Input for group 1 (e.g., original IPD), the reference
#'   of the relative absolute error. A \code{data.frame} or tibble, or a path
#'   to a \code{.csv}, \code{.RData}, or \code{.rda} file. See
#'   \code{\link{load_ipd}} for details.
#' @param data_group2   Input for group 2 (e.g., emulated IPD). Same accepted
#'   formats as \code{data_group1}.
#' @param time_var      Character. Name of the time-to-event column. Default
#'   \code{"TIME"}.
#' @param event_var     Character. Name of the event indicator column
#'   (1 = event, 0 = censored). Default \code{"EVENT"}.
#' @param subgroup_vars Character vector or \code{NULL}. Each element is a
#'   column name (e.g., \code{"SEX"}) or an interaction term (e.g.,
#'   \code{"SEX:REGION"}). If \code{NULL} (default), only the overall
#'   population is computed.
#' @param times         Numeric vector or \code{NULL}. Times at which S(t) is
#'   compared. If \code{NULL} (default), S(t) is not computed.
#' @param tau_rmst      Numeric scalar or \code{NULL}. Truncation time of the
#'   RMST. If \code{NULL} (default), the RMST is not computed.
#' @param arm_var       Character or \code{NULL}. Name of the column with the
#'   treatment arm, which must exist in both data sets. If \code{NULL}
#'   (default), the arms are not separated.
#' @param arm_ref       Character or \code{NULL}. Reference arm of the hazard
#'   ratio. If \code{NULL} (default), the first level of a factor or the first
#'   value in sorted order.
#' @param conf_level    Numeric in \code{(0, 1)}. Confidence level. Default
#'   \code{0.95}.
#' @param label_group1  Character. Label for group 1 in the \code{print()}
#'   output. Default \code{"g1"}.
#' @param label_group2  Character. Label for group 2 in the \code{print()}
#'   output. Default \code{"g2"}.
#'
#' @return An object of class \code{c("EvalStats", "data.frame")} with one row
#'   per stratum, arm, and statistic. Columns:
#' \describe{
#'   \item{\code{subgroup_spec}, \code{stratum}}{Subgroup specification and
#'     its level, or \code{"Overall"}.}
#'   \item{\code{arm}}{Treatment arm, \code{"<arm> vs <reference>"} for the
#'     hazard ratio, or \code{"All"} when \code{arm_var = NULL}.}
#'   \item{\code{statistic}}{\code{"median"}, \code{"surv"}, \code{"rmst"},
#'     or \code{"hr"}.}
#'   \item{\code{time}}{Time of S(t) or truncation time of the RMST.}
#'   \item{\code{est_group1}, \code{lower_group1}, \code{upper_group1}}{
#'     Estimate and confidence limits of group 1.}
#'   \item{\code{est_group2}, \code{lower_group2}, \code{upper_group2}}{
#'     Estimate and confidence limits of group 2.}
#'   \item{\code{diff}}{\code{est_group2 - est_group1}.}
#'   \item{\code{rae}}{Relative absolute error of the estimate.}
#'   \item{\code{rae_max}}{Largest relative absolute error among the estimate
#'     and the confidence limits.}
#' }
#' The attribute \code{max_rae} is a \code{data.frame} with the maximum of
#' \code{rae_max} per specification and statistic.
#'
#' @references
#' Zhao, Z., Ren, Z., Zhai, G., Hu, F., Ma, W., Xie, E., and Shi, Q. (2025).
#' SynthIPD: assumption-lean synthetic individual patient data generation.
#' arXiv:2509.16466v1.
#'
#' @seealso \code{\link{summarytable}}, \code{\link{summarymulti}},
#'   \code{\link{km_est}}
#'
#' @examples
#' ipd    <- gen_dummy_data(seed = 42)
#' ipd_os <- ipd[ipd$TYPE == "OS", ]
#'
#' # -------------------------------------------------------------------
#' # 1. Median, 12- and 24-month survival, and RMST by region
#' # -------------------------------------------------------------------
#' comparestats(
#'   data_group1   = ipd_os[ipd_os$GROUP == "1", ],
#'   data_group2   = ipd_os[ipd_os$GROUP == "2", ],
#'   subgroup_vars = "REGION",
#'   times         = c(12, 24),
#'   tau_rmst      = 24,
#'   label_group1  = "Original",
#'   label_group2  = "Emulated"
#' )
#'
#' # -------------------------------------------------------------------
#' # 2. Two-arm trials: the hazard ratio is compared as well
#' # -------------------------------------------------------------------
#' emu    <- gen_dummy_data(seed = 1)
#' emu_os <- emu[emu$TYPE == "OS", ]
#' res <- comparestats(
#'   data_group1  = ipd_os,
#'   data_group2  = emu_os,
#'   arm_var      = "GROUP",
#'   arm_ref      = "2",
#'   label_group1 = "Original",
#'   label_group2 = "Emulated"
#' )
#' res
#' attr(res, "max_rae")
#'
#' @export
comparestats <- function(data_group1,
                         data_group2,
                         time_var      = "TIME",
                         event_var     = "EVENT",
                         subgroup_vars = NULL,
                         times         = NULL,
                         tau_rmst      = NULL,
                         arm_var       = NULL,
                         arm_ref       = NULL,
                         conf_level    = 0.95,
                         label_group1  = "g1",
                         label_group2  = "g2") {

  # ---------------------------------------------------------------------------
  # Step 1: Load and validate the input
  # ---------------------------------------------------------------------------
  data_group1 <- .check_ipd(load_ipd(data_group1), time_var, event_var,
                            "data_group1")
  data_group2 <- .check_ipd(load_ipd(data_group2), time_var, event_var,
                            "data_group2")
  specs       <- .make_specs(subgroup_vars, include_overall = TRUE)
  z           <- .check_conf_level(conf_level)

  if (!is.null(times)) {
    if (!is.numeric(times) || length(times) == 0L ||
        any(!is.finite(times)) || any(times <= 0))
      stop("'times' must be a vector of positive numbers.", call. = FALSE)
    times <- sort(unique(times))
  }
  if (!is.null(tau_rmst) &&
      (!is.numeric(tau_rmst) || length(tau_rmst) != 1L ||
       !is.finite(tau_rmst) || tau_rmst <= 0))
    stop("'tau_rmst' must be a single positive number.", call. = FALSE)

  if (!is.null(arm_var)) {
    if (!is.character(arm_var) || length(arm_var) != 1L ||
        !arm_var %in% names(data_group1) || !arm_var %in% names(data_group2))
      stop("'arm_var' must be the name of a column of both data sets.",
           call. = FALSE)
    if (arm_var %in% trimws(unlist(strsplit(specs, ":", fixed = TRUE))))
      stop("'arm_var' must not be used in 'subgroup_vars'.", call. = FALSE)
    arms <- names(.split_strata(data_group1, data_group2, arm_var))
    if (length(arms) < 2L)
      stop("'arm_var' must have at least two different values.", call. = FALSE)
    if (is.null(arm_ref)) {
      arm_ref <- if (is.factor(data_group1[[arm_var]])) {
        intersect(levels(data_group1[[arm_var]]), arms)[1L]
      } else {
        arms[1L]
      }
    }
    arm_ref <- as.character(arm_ref)
    if (length(arm_ref) != 1L || !arm_ref %in% arms)
      stop(sprintf("'arm_ref' must be one of the values of '%s': %s.",
                   arm_var, paste(arms, collapse = ", ")), call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Internal helper: statistics of one arm in one data set. Matrix with one
  # row per statistic and the columns estimate, lower, and upper.
  # ---------------------------------------------------------------------------
  .arm_stats <- function(d) {
    t_last <- max(d[[time_var]])
    km     <- .km_stepfun(d[[time_var]], d[[event_var]], t_last, z)
    rbind(
      unlist(.extract_median_ci(km, t_last)),
      do.call(rbind, lapply(times, function(t) .surv_at(km, t, t_last))),
      if (!is.null(tau_rmst)) .rmst(km, tau_rmst, t_last, z)
    )
  }

  # ---------------------------------------------------------------------------
  # Internal helper: hazard ratio of an arm versus the reference in one data
  # set
  # ---------------------------------------------------------------------------
  .arm_hr <- function(d_arm, d_ref) {
    d <- rbind(d_arm[, c(time_var, event_var)], d_ref[, c(time_var, event_var)])
    rbind(.cox_hr(d[[time_var]], d[[event_var]],
                  rep(c(TRUE, FALSE), c(nrow(d_arm), nrow(d_ref))), z))
  }

  # ---------------------------------------------------------------------------
  # Internal helper: combine the statistics of the two data sets
  # ---------------------------------------------------------------------------
  .make_rows <- function(spec, stratum, arm, statistic, time, est1, est2) {
    rae <- .rae(est1, est2)
    data.frame(
      subgroup_spec = spec,
      stratum       = stratum,
      arm           = arm,
      statistic     = statistic,
      time          = time,
      est_group1    = est1[, 1L],
      lower_group1  = est1[, 2L],
      upper_group1  = est1[, 3L],
      est_group2    = est2[, 1L],
      lower_group2  = est2[, 2L],
      upper_group2  = est2[, 3L],
      diff          = est2[, 1L] - est1[, 1L],
      rae           = rae[, 1L],
      rae_max       = apply(rae, 1L, .max_na),
      row.names        = NULL,
      stringsAsFactors = FALSE
    )
  }

  stat_names <- c("median", rep("surv", length(times)),
                  if (!is.null(tau_rmst)) "rmst")
  stat_times <- c(NA_real_, times, tau_rmst)

  # ---------------------------------------------------------------------------
  # Internal helper: all statistics of one stratum
  # ---------------------------------------------------------------------------
  .one_stratum <- function(spec, stratum, d1, d2) {
    if (is.null(arm_var)) {
      cells <- list(All = list(d1 = d1, d2 = d2))
    } else {
      cells <- .split_strata(d1, d2, arm_var)
    }
    empty <- vapply(cells, function(st) nrow(st$d1) == 0L || nrow(st$d2) == 0L,
                    logical(1))
    for (a in names(cells)[empty]) {
      warning(sprintf(
        "Spec '%s', stratum '%s', arm '%s': empty subset in one group. Skipped.",
        spec, stratum, a
      ), call. = FALSE)
    }
    cells <- cells[!empty]

    rows <- lapply(names(cells), function(a) {
      .make_rows(spec, stratum, a, stat_names, stat_times,
                 .arm_stats(cells[[a]]$d1), .arm_stats(cells[[a]]$d2))
    })
    if (!is.null(arm_var) && arm_ref %in% names(cells)) {
      ref     <- cells[[arm_ref]]
      rows_hr <- lapply(setdiff(names(cells), arm_ref), function(a) {
        .make_rows(spec, stratum, sprintf("%s vs %s", a, arm_ref), "hr",
                   NA_real_, .arm_hr(cells[[a]]$d1, ref$d1),
                   .arm_hr(cells[[a]]$d2, ref$d2))
      })
      rows <- c(rows, rows_hr)
    }
    do.call(rbind, rows)
  }

  # ---------------------------------------------------------------------------
  # Step 2: Compute all blocks
  # ---------------------------------------------------------------------------
  out <- do.call(rbind, lapply(specs, function(spec) {
    strata <- .split_strata(data_group1, data_group2, spec)
    empty  <- vapply(strata, function(st) nrow(st$d1) == 0L || nrow(st$d2) == 0L,
                     logical(1))
    for (s in names(strata)[empty]) {
      warning(sprintf(
        "Spec '%s', stratum '%s': empty subset in one group. Skipped.",
        spec, s
      ), call. = FALSE)
    }
    do.call(rbind, lapply(names(strata)[!empty], function(s) {
      .one_stratum(spec, s, strata[[s]]$d1, strata[[s]]$d2)
    }))
  }))
  if (is.null(out))
    stop("No stratum has data in both groups.", call. = FALSE)
  rownames(out) <- NULL

  # ---------------------------------------------------------------------------
  # Step 3: Report the statistics that cannot be estimated
  # ---------------------------------------------------------------------------
  no_est <- is.na(out$est_group1) | is.na(out$est_group2)
  n_time <- sum(no_est & out$statistic %in% c("surv", "rmst"))
  if (n_time > 0L)
    warning(sprintf(paste("S(t) or RMST is NA in %d row(s): the time is beyond",
                          "the last observed time of the data."), n_time),
            call. = FALSE)
  n_hr <- sum(no_est & out$statistic == "hr")
  if (n_hr > 0L)
    warning(sprintf(paste("The hazard ratio is NA in %d row(s): the estimate",
                          "is not finite."), n_hr), call. = FALSE)

  # ---------------------------------------------------------------------------
  # Step 4: Maximum relative absolute error per specification and statistic
  # ---------------------------------------------------------------------------
  max_rae <- .summarise_sets(out, c("subgroup_spec", "statistic", "time"),
                             "rae_max")
  max_rae <- max_rae[, c("subgroup_spec", "statistic", "time", "max")]
  names(max_rae)[4L] <- "max_rae"

  # ---------------------------------------------------------------------------
  # Step 5: Attach metadata and S3 class
  # ---------------------------------------------------------------------------
  attr(out, "max_rae")      <- max_rae
  attr(out, "times")        <- times
  attr(out, "tau_rmst")     <- tau_rmst
  attr(out, "arm_var")      <- arm_var
  attr(out, "arm_ref")      <- arm_ref
  attr(out, "conf_level")   <- conf_level
  attr(out, "time_var")     <- time_var
  attr(out, "event_var")    <- event_var
  attr(out, "label_group1") <- label_group1
  attr(out, "label_group2") <- label_group2

  class(out) <- c("EvalStats", "data.frame")
  out
}
