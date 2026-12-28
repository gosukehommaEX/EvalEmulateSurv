test_that("rmse: returns correct list structure (overall)", {
  res <- rmse(grp1_os, grp2_os,
              time_var = "TIME", event_var = "EVENT")
  expect_named(res, c("by_stratum", "aggregate", "method_avg",
                      "tau_input", "n_points"))
  expect_equal(res$n_points, 100L)
})

test_that("rmse: value is non-negative", {
  res <- rmse(grp1_os, grp2_os,
              time_var = "TIME", event_var = "EVENT")
  expect_true(res$by_stratum$rmse >= 0)
})

test_that("rmse: identical data yields 0", {
  res <- rmse(grp1_os, grp1_os,
              time_var = "TIME", event_var = "EVENT")
  expect_equal(res$by_stratum$rmse, 0, tolerance = 1e-10)
})

test_that("rmse: tau_input stored correctly", {
  res_null <- rmse(grp1_os, grp2_os,
                   time_var = "TIME", event_var = "EVENT", tau = NULL)
  res_tau  <- rmse(grp1_os, grp2_os,
                   time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_null(res_null$tau_input)
  expect_equal(res_tau$tau_input, tau_os)
})

test_that("rmse: n_points argument is respected", {
  res <- rmse(grp1_os, grp2_os,
              time_var = "TIME", event_var = "EVENT", n_points = 50L)
  expect_equal(res$n_points, 50L)
})

test_that("rmse: subgroup results all non-negative", {
  res <- rmse(grp1_os, grp2_os,
              time_var     = "TIME", event_var = "EVENT",
              subgroup_var = "REGION")
  expect_true(all(res$by_stratum$rmse >= 0))
})

test_that("rmse: include_overall prepends Overall row", {
  res <- rmse(grp1_os, grp2_os,
              time_var        = "TIME", event_var = "EVENT",
              subgroup_var    = "SEX",
              include_overall = TRUE)
  expect_equal(res$by_stratum$subgroup_spec[1], "Overall")
})

test_that("rmse: small data match independently computed values", {
  res <- rmse(small1, small2, subgroup_var = "SEX", include_overall = TRUE)
  expect_equal(res$by_stratum$rmse,
               c(0.06762397923812, 0.16286165832720242, 0.12956926504555177),
               tolerance = 1e-10)
  expect_equal(res$aggregate$rmse_aggregate[2], 0.1462154616863771,
               tolerance = 1e-10)
})

test_that("rmse: invalid n_points is rejected", {
  expect_error(rmse(small1, small2, n_points = 1), "'n_points'")
  expect_error(rmse(small1, small2, n_points = NA_real_), "'n_points'")
})
