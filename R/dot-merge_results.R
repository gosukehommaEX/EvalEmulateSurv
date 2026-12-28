#' Merge Metrics and Descriptive Statistics for One Specification
#'
#' @param res_nauc Output of \code{nauc()}.
#' @param res_ks Output of \code{ksdist()}.
#' @param res_rmse Output of \code{rmse()}.
#' @param desc_df A \code{data.frame} of descriptive statistics with columns
#'   \code{subgroup_spec} and \code{stratum}.
#' @param is_overall Logical scalar. \code{TRUE} for the overall block, whose
#'   aggregate columns are \code{NA}.
#'
#' @return A \code{data.frame} with one row per stratum of \code{desc_df}.
#'
#' @noRd
.merge_results <- function(res_nauc, res_ks, res_rmse, desc_df,
                           is_overall) {

  # Metric columns from by_stratum
  df_nauc <- res_nauc$by_stratum[, c("subgroup_spec", "stratum", "nauc")]
  df_ks   <- res_ks$by_stratum[,   c("subgroup_spec", "stratum",
                                     "ks", "t_max_gap")]
  df_rmse <- res_rmse$by_stratum[, c("subgroup_spec", "stratum", "rmse")]

  # Merge metrics on subgroup_spec + stratum
  df <- merge(df_nauc, df_ks,   by = c("subgroup_spec", "stratum"),
              sort = FALSE)
  df <- merge(df,      df_rmse, by = c("subgroup_spec", "stratum"),
              sort = FALSE)

  # Merge descriptive stats
  df <- merge(desc_df, df, by = c("subgroup_spec", "stratum"), sort = FALSE)

  # Aggregate columns: NA for Overall (single stratum, no aggregation needed)
  if (is_overall) {
    df$nauc_aggregate <- NA_real_
    df$ks_aggregate   <- NA_real_
    df$rmse_aggregate <- NA_real_
  } else {
    agg_nauc <- res_nauc$aggregate[, c("subgroup_spec", "nauc_aggregate")]
    agg_ks   <- res_ks$aggregate[,   c("subgroup_spec", "ks_aggregate")]
    agg_rmse <- res_rmse$aggregate[, c("subgroup_spec", "rmse_aggregate")]

    df <- merge(df, agg_nauc, by = "subgroup_spec", sort = FALSE)
    df <- merge(df, agg_ks,   by = "subgroup_spec", sort = FALSE)
    df <- merge(df, agg_rmse, by = "subgroup_spec", sort = FALSE)
  }

  df
}
