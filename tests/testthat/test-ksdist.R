test_that("ksdist: returns correct list structure (overall)", {
  res <- ksdist(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_named(res, c("by_stratum", "aggregate", "method_avg", "tau"))
  expect_named(res$by_stratum,
               c("subgroup_spec", "stratum", "n_group1", "n_group2",
                 "n_total", "ks", "t_max_gap"))
})

test_that("ksdist: value is in [0, 1]", {
  res <- ksdist(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(res$by_stratum$ks >= 0 & res$by_stratum$ks <= 1)
})

test_that("ksdist: identical data yields 0", {
  res <- ksdist(grp1_os, grp1_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_equal(res$by_stratum$ks, 0, tolerance = 1e-10)
})

test_that("ksdist: t_max_gap is within [0, tau]", {
  res <- ksdist(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(res$by_stratum$t_max_gap >= 0)
  expect_true(res$by_stratum$t_max_gap <= tau_os)
})

test_that("ksdist: subgroup results have correct subgroup_spec column", {
  res <- ksdist(grp1_os, grp2_os,
                time_var     = "TIME", event_var = "EVENT",
                tau          = tau_os,
                subgroup_var = "SEX")
  expect_true(all(res$by_stratum$subgroup_spec == "SEX"))
  expect_setequal(res$by_stratum$stratum,
                  sort(unique(c(grp1_os$SEX, grp2_os$SEX))))
})

test_that("ksdist: include_overall prepends Overall row", {
  res <- ksdist(grp1_os, grp2_os,
                time_var        = "TIME", event_var = "EVENT",
                tau             = tau_os,
                subgroup_var    = "SEX",
                include_overall = TRUE)
  expect_equal(res$by_stratum$subgroup_spec[1], "Overall")
})

test_that("ksdist: KS <= 1 for interaction subgroup", {
  res <- ksdist(grp1_os, grp2_os,
                time_var     = "TIME", event_var = "EVENT",
                tau          = tau_os,
                subgroup_var = "SEX:REGION")
  expect_true(all(res$by_stratum$ks >= 0 & res$by_stratum$ks <= 1))
})

test_that("ksdist: small data match independently computed values", {
  res <- ksdist(small1, small2, tau = 16, subgroup_var = "SEX",
                include_overall = TRUE)
  expect_equal(res$by_stratum$ks, c(13 / 96, 13 / 72, 5 / 24),
               tolerance = 1e-12)
  expect_equal(res$by_stratum$t_max_gap, c(11, 9, 13))
  expect_equal(res$aggregate$ks_aggregate[2], (13 / 72 + 5 / 24) / 2,
               tolerance = 1e-12)
})

test_that("ksdist: t_max_gap is NA for identical curves", {
  expect_true(is.na(ksdist(small1, small1)$by_stratum$t_max_gap))
})

test_that("ksdist: a gap that opens at time 0 is found", {
  a <- data.frame(TIME = c(0, 5), EVENT = 1)
  b <- data.frame(TIME = c(3, 5), EVENT = 1)
  res <- ksdist(a, b)$by_stratum
  expect_equal(res$ks, 0.5)
  expect_equal(res$t_max_gap, 0)
})
