#' Bootstrap Reference for NAUC, K-S Distance, and RMSE
#'
#' @description
#' The metrics depend on the sample size and on the shape of the curves, so
#' that a value such as 0.05 is hard to judge on its own. This function gives
#' the values that would be obtained if group 2 were a random sample of the
#' patients of group 1, and shows where the observed values lie in that
#' reference distribution.
#'
#' @details
#' For each stratum with \eqn{n_1} patients in group 1 and \eqn{n_2} patients
#' in group 2, \code{n_boot} data sets of \eqn{n_2} patients are drawn from
#' group 1 with replacement (times and event indicators together; Efron,
#' 1981), and the metrics between group 1 and each of them are computed with
#' the same settings as the observed metrics. The aggregates over the strata
#' are computed within each replicate.
#'
#' \strong{Interpretation of \code{percentile}:}
#'
#' It is the percentage of the reference values that do not exceed the
#' observed value. With group 1 the original and group 2 the emulated IPD, a
#' small percentile means that the emulated data are closer to the original
#' data than a random draw of patients from the original data would usually
#' be. A percentile near 100 means that the deviation is larger than sampling
#' variation explains.
#'
#' The reference describes sampling from the original data, not a second trial
#' in the same population: two independent samples also differ by the sampling
#' error of the original data, and usually give larger values than this
#' reference. The percentile is a descriptive measure and not a p-value.
#'
#' @param data_group1      Input for group 1 (e.g., original IPD), from which
#'   the reference data sets are drawn. A \code{data.frame} or tibble, or a
#'   path to a \code{.csv}, \code{.RData}, or \code{.rda} file. See
#'   \code{\link{load_ipd}} for details.
#' @param data_group2      Input for group 2 (e.g., emulated IPD). Same
#'   accepted formats as \code{data_group1}.
#' @param time_var         Character. Name of the time-to-event column.
#'   Default \code{"TIME"}.
#' @param event_var        Character. Name of the event indicator column
#'   (1 = event, 0 = censored). Default \code{"EVENT"}.
#' @param tau              Numeric scalar. Truncation time for NAUC and K-S
#'   distance. If \code{NULL} (default), the maximum observed time across
#'   both groups. RMSE is computed over the full observation range.
#' @param subgroup_vars    Character vector or \code{NULL}. Subgroup
#'   specifications, as in \code{\link{summarytable}}. When the data contain
#'   several treatment arms, use the arm column (e.g., \code{"ARM"} or
#'   \code{"SEX:ARM"}) to evaluate each arm.
#' @param n_points         Positive integer. Number of evaluation points for
#'   the RMSE. Default \code{100L}.
#' @param n_boot           Integer. Number of reference data sets. Default
#'   \code{1000L}.
#' @param level            Numeric in \code{(0, 1)}. Probability of the
#'   central range given by \code{boot_lower} and \code{boot_upper}. Default
#'   \code{0.95}.
#' @param seed             Integer or \code{NULL}. Passed to
#'   \code{set.seed()}. If \code{NULL} (default), the current state of the
#'   random number generator is used.
#' @param label_group1     Character. Label for group 1 in the \code{print()}
#'   output. Default \code{"g1"}.
#' @param label_group2     Character. Label for group 2 in the \code{print()}
#'   output. Default \code{"g2"}.
#' @param nauc_method_avg  Character. Aggregation method for NAUC,
#'   \code{"weighted"} (default) or \code{"simple"}.
#' @param ks_method_avg    Character. Aggregation method for K-S distance,
#'   \code{"simple"} (default) or \code{"weighted"}.
#' @param rmse_method_avg  Character. Aggregation method for RMSE,
#'   \code{"simple"} (default) or \code{"weighted"}.
#' @param nauc_method_int  Character. How the NAUC integral is computed,
#'   \code{"exact"} (default) or \code{"right"}. See \code{\link{nauc}}.
#'
#' @return An object of class \code{c("EvalBoot", "data.frame")} with one row
#'   per stratum and metric. Columns:
#' \describe{
#'   \item{\code{subgroup_spec}, \code{stratum}}{Subgroup specification and
#'     its level, or \code{"Overall"}. The aggregate over the strata has
#'     \code{stratum = "[Aggregate]"}.}
#'   \item{\code{n_group1}, \code{n_group2}}{Sample sizes.}
#'   \item{\code{metric}}{\code{"nauc"}, \code{"ks"}, or \code{"rmse"}.}
#'   \item{\code{observed}}{Observed value, as in \code{\link{summarytable}}.}
#'   \item{\code{boot_mean}, \code{boot_sd}}{Mean and standard deviation of
#'     the reference distribution.}
#'   \item{\code{boot_lower}, \code{boot_median}, \code{boot_upper}}{Median
#'     and limits of the central range of the reference distribution.}
#'   \item{\code{percentile}}{Percentage of reference values that do not
#'     exceed the observed value.}
#' }
#'
#' @references
#' Efron, B. (1981). Censored data and the bootstrap. \emph{Journal of the
#' American Statistical Association}, 76(374), 312-319.
#'
#' @seealso \code{\link{summarytable}}, \code{\link{nauc}},
#'   \code{\link{ksdist}}, \code{\link{rmse}}
#'
#' @examples
#' ipd    <- gen_dummy_data(seed = 42)
#' ipd_os <- ipd[ipd$TYPE == "OS", ]
#'
#' # A larger n_boot (e.g., the default 1000) is recommended in practice
#' bootref(
#'   data_group1   = ipd_os[ipd_os$GROUP == "1", ],
#'   data_group2   = ipd_os[ipd_os$GROUP == "2", ],
#'   tau           = 36,
#'   subgroup_vars = "SEX",
#'   n_boot        = 200,
#'   seed          = 1,
#'   label_group1  = "Original",
#'   label_group2  = "Emulated"
#' )
#'
#' @export
bootref <- function(data_group1,
                    data_group2,
                    time_var        = "TIME",
                    event_var       = "EVENT",
                    tau             = NULL,
                    subgroup_vars   = NULL,
                    n_points        = 100L,
                    n_boot          = 1000L,
                    level           = 0.95,
                    seed            = NULL,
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

  if (!is.numeric(n_boot) || length(n_boot) != 1L || !is.finite(n_boot) ||
      n_boot < 2)
    stop("'n_boot' must be a single integer >= 2.", call. = FALSE)
  n_boot <- as.integer(n_boot)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1)
    stop("'level' must be a single number in (0, 1).", call. = FALSE)

  # ---------------------------------------------------------------------------
  # Step 1: Load the data and compute the observed metrics
  # ---------------------------------------------------------------------------
  data_group1 <- .check_ipd(load_ipd(data_group1), time_var, event_var,
                            "data_group1")
  data_group2 <- .check_ipd(load_ipd(data_group2), time_var, event_var,
                            "data_group2")
  observed <- summarytable(
    data_group1     = data_group1,     data_group2     = data_group2,
    time_var        = time_var,        event_var       = event_var,
    tau             = tau,             subgroup_vars   = subgroup_vars,
    n_points        = n_points,
    nauc_method_avg = nauc_method_avg, ks_method_avg   = ks_method_avg,
    rmse_method_avg = rmse_method_avg, nauc_method_int = nauc_method_int
  )
  tau      <- attr(observed, "tau")
  n_points <- attr(observed, "n_points")
  metrics  <- c("nauc", "ks", "rmse")
  method   <- c(nauc = nauc_method_avg, ks = ks_method_avg,
                rmse = rmse_method_avg)

  # ---------------------------------------------------------------------------
  # Internal helper: metrics between d1 and n_boot data sets of n2 patients
  # drawn from d1 with replacement. Matrix with one column per data set.
  # ---------------------------------------------------------------------------
  .boot_one <- function(d1, n2) {
    t1     <- d1[[time_var]]
    e1     <- d1[[event_var]]
    t_last <- max(t1)
    km1    <- .km_stepfun(t1, e1, t_last)
    km1_t  <- km1[km1$time <= tau, ]
    vapply(seq_len(n_boot), function(b) {
      id    <- sample.int(length(t1), n2, replace = TRUE)
      km2   <- .km_stepfun(t1[id], e1[id], t_last)
      km2_t <- km2[km2$time <= tau, ]
      c(nauc = .nauc_value(km1_t, km2_t, tau, nauc_method_int),
        ks   = .ks_value(km1_t, km2_t)[["ks"]],
        rmse = .rmse_value(km1, km2, t_last, n_points))
    }, numeric(3))
  }

  # ---------------------------------------------------------------------------
  # Internal helper: reference distributions of one specification, in the
  # order of the rows of .metrics_long(). Matrix with one row per stratum (or
  # aggregate) and metric.
  # ---------------------------------------------------------------------------
  .boot_spec <- function(spec) {
    rows   <- observed[observed$subgroup_spec == spec, ]
    strata <- .split_strata(data_group1, data_group2, spec)[rows$stratum]
    boot   <- lapply(strata, function(st) .boot_one(st$d1, nrow(st$d2)))
    if (spec != "Overall") {
      n_total <- rows$n_group1 + rows$n_group2
      agg     <- lapply(metrics, function(m) {
        w <- if (method[[m]] == "weighted") n_total else rep(1, nrow(rows))
        drop(w %*% do.call(rbind, lapply(boot, function(b) b[m, ]))) / sum(w)
      })
      boot <- c(boot, list(do.call(rbind, agg)))
    }
    do.call(rbind, boot)
  }

  # ---------------------------------------------------------------------------
  # Step 2: Draw the reference data sets
  # ---------------------------------------------------------------------------
  if (!is.null(seed)) set.seed(seed)
  boot  <- do.call(rbind, lapply(unique(observed$subgroup_spec), .boot_spec))
  probs <- c((1 - level) / 2, 0.5, (1 + level) / 2)

  # ---------------------------------------------------------------------------
  # Step 3: Summarise the reference distributions
  # ---------------------------------------------------------------------------
  out <- .metrics_long(observed)
  names(out)[names(out) == "value"] <- "observed"
  quant           <- apply(boot, 1L, stats::quantile, probs = probs,
                           names = FALSE)
  out$boot_mean   <- rowMeans(boot)
  out$boot_sd     <- apply(boot, 1L, stats::sd)
  out$boot_lower  <- quant[1L, ]
  out$boot_median <- quant[2L, ]
  out$boot_upper  <- quant[3L, ]
  # Tolerance: equal values can differ by a rounding error
  tol             <- sqrt(.Machine$double.eps)
  out$percentile  <- 100 * rowMeans(boot <= out$observed + tol)

  # ---------------------------------------------------------------------------
  # Step 4: Attach metadata and S3 class
  # ---------------------------------------------------------------------------
  attr(out, "tau")             <- tau
  attr(out, "n_boot")          <- n_boot
  attr(out, "level")           <- level
  attr(out, "seed")            <- seed
  attr(out, "n_points")        <- n_points
  attr(out, "nauc_method_avg") <- nauc_method_avg
  attr(out, "nauc_method_int") <- nauc_method_int
  attr(out, "ks_method_avg")   <- ks_method_avg
  attr(out, "rmse_method_avg") <- rmse_method_avg
  attr(out, "time_var")        <- time_var
  attr(out, "event_var")       <- event_var
  attr(out, "label_group1")    <- label_group1
  attr(out, "label_group2")    <- label_group2

  class(out) <- c("EvalBoot", "data.frame")
  out
}
