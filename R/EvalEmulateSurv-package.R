#' EvalEmulateSurv: Evaluation of Emulated Survival Individual Patient Data
#'
#' @description
#' Tools to evaluate how well emulated individual patient data (IPD)
#' reproduces the original IPD for survival endpoints. The main functions are
#' \code{\link{summarytable}} and \code{\link{kmplot}}, which combine the
#' three metrics computed by \code{\link{nauc}}, \code{\link{ksdist}}, and
#' \code{\link{rmse}} with the Kaplan-Meier estimates of \code{\link{km_est}}.
#' \code{\link{comparestats}} compares summary statistics,
#' \code{\link{bootref}} gives a bootstrap reference for the metrics, and
#' \code{\link{summarymulti}} evaluates several emulated data sets.
#'
#' @importFrom stats qnorm rbinom rexp setNames weighted.mean
#' @importFrom utils globalVariables
#' @keywords internal
"_PACKAGE"

# Column names used inside ggplot2::aes() in kmplot(); declared here to avoid
# R CMD check NOTEs.
globalVariables(c("xmin", "xmax", "ymin", "ymax", "time",
                  "surv", "group", "t_max_gap", "x_annot", "label"))
