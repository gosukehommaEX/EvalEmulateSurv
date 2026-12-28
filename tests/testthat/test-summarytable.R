test_that("summarytable: returns EvalMetrics class", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  expect_s3_class(res, "EvalMetrics")
  expect_s3_class(res, "data.frame")
})

test_that("summarytable: required columns are present", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  expect_true(all(c("subgroup_spec", "stratum",
                    "n_group1", "n_group2",
                    "events_group1", "events_group2",
                    "median_group1", "median_ci_group1",
                    "median_group2", "median_ci_group2",
                    "nauc", "ks", "t_max_gap", "rmse",
                    "nauc_aggregate", "ks_aggregate",
                    "rmse_aggregate") %in% names(res)))
})

test_that("summarytable: event counts are consistent with n", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  ov  <- res[res$subgroup_spec == "Overall", ]
  expect_true(ov$events_group1 <= ov$n_group1)
  expect_true(ov$events_group2 <= ov$n_group2)
})

test_that("summarytable: median_ci columns are character strings", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  expect_type(res$median_ci_group1, "character")
  expect_type(res$median_ci_group2, "character")
})

test_that("summarytable: label_group1/2 stored in attributes", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var     = "TIME", event_var = "EVENT",
                      tau          = tau_os,
                      label_group1 = "Original",
                      label_group2 = "Emulated")
  expect_equal(attr(res, "label_group1"), "Original")
  expect_equal(attr(res, "label_group2"), "Emulated")
})

test_that("summarytable: Overall block is always present", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  expect_true("Overall" %in% res$subgroup_spec)
})

test_that("summarytable: subgroup block present when specified", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var      = "TIME", event_var = "EVENT",
                      tau           = tau_os,
                      subgroup_vars = "REGION")
  expect_true("REGION" %in% res$subgroup_spec)
})

test_that("summarytable: interaction subgroup_var produces correct spec", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var      = "TIME", event_var = "EVENT",
                      tau           = tau_os,
                      subgroup_vars = "SEX:REGION")
  expect_true("SEX:REGION" %in% res$subgroup_spec)
})

test_that("summarytable: nauc_aggregate is NA for Overall block", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  ov_rows <- res[res$subgroup_spec == "Overall", ]
  expect_true(all(is.na(ov_rows$nauc_aggregate)))
  expect_true(all(is.na(ov_rows$ks_aggregate)))
  expect_true(all(is.na(ov_rows$rmse_aggregate)))
})

test_that("summarytable: all metric values are non-negative", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var      = "TIME", event_var = "EVENT",
                      tau           = tau_os,
                      subgroup_vars = c("SEX", "REGION"))
  expect_true(all(res$nauc >= 0, na.rm = TRUE))
  expect_true(all(res$ks   >= 0, na.rm = TRUE))
  expect_true(all(res$rmse >= 0, na.rm = TRUE))
})

test_that("summarytable: nauc and ks are in [0, 1]", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var      = "TIME", event_var = "EVENT",
                      tau           = tau_os,
                      subgroup_vars = "REGION")
  expect_true(all(res$nauc <= 1, na.rm = TRUE))
  expect_true(all(res$ks   <= 1, na.rm = TRUE))
})

test_that("summarytable: metadata attributes are attached", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  expect_equal(attr(res, "tau"),        tau_os)
  expect_equal(attr(res, "time_var"),   "TIME")
  expect_equal(attr(res, "event_var"),  "EVENT")
  expect_equal(attr(res, "n_points"),   100L)
})

test_that("summarytable: metrics equal those of the single functions", {
  res <- summarytable(small1, small2, tau = 16, subgroup_vars = "SEX")
  expect_equal(res$stratum, c("Overall", "F", "M"))
  expect_equal(res$nauc, c(2629 / 55296, 151 / 1152, 5 / 48))
  expect_equal(res$ks, c(13 / 96, 13 / 72, 5 / 24))
  expect_equal(res$rmse[1], 0.06762397923812, tolerance = 1e-10)
  expect_equal(res$nauc_aggregate[2:3], rep((151 / 1152 + 5 / 48) / 2, 2))
  right <- summarytable(small1, small2, tau = 16, nauc_method_int = "right")
  expect_equal(right$nauc, 3139 / 55296)
  expect_equal(attr(right, "nauc_method_int"), "right")
})

test_that("summarytable: a stratum empty in one group is skipped", {
  expect_warning(
    res <- summarytable(grp1_os, grp2_no_us, tau = tau_os,
                        subgroup_vars = "REGION"),
    "stratum 'US': empty subset in one group. Skipped", fixed = TRUE
  )
  expect_equal(res$stratum, c("Overall", "EU", "OTHERS"))
})

test_that("summarytable: an error is given when no stratum is common", {
  a <- transform(small1, ARM = "A")
  b <- transform(small2, ARM = "B")
  expect_error(suppressWarnings(summarytable(a, b, subgroup_vars = "ARM")),
               "No stratum")
})
