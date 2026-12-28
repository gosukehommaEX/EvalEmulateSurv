test_that("nauc: returns correct list structure (overall)", {
  res <- nauc(grp1_os, grp2_os,
              time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_named(res, c("by_stratum", "aggregate", "method_avg", "method_int",
                      "tau"))
  expect_s3_class(res$by_stratum, "data.frame")
  expect_s3_class(res$aggregate,  "data.frame")
})

test_that("nauc: value is in [0, 1]", {
  res <- nauc(grp1_os, grp2_os,
              time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(res$by_stratum$nauc >= 0 & res$by_stratum$nauc <= 1)
})

test_that("nauc: identical data yields 0", {
  res <- nauc(grp1_os, grp1_os,
              time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_equal(res$by_stratum$nauc, 0, tolerance = 1e-10)
})

test_that("nauc: subgroup results have correct subgroup_spec column", {
  res <- nauc(grp1_os, grp2_os,
              time_var     = "TIME", event_var = "EVENT",
              tau          = tau_os,
              subgroup_var = "REGION")
  expect_true(all(res$by_stratum$subgroup_spec == "REGION"))
  expect_setequal(res$by_stratum$stratum,
                  sort(unique(c(grp1_os$REGION, grp2_os$REGION))))
})

test_that("nauc: interaction subgroup_var produces correct number of strata", {
  res <- nauc(grp1_os, grp2_os,
              time_var     = "TIME", event_var = "EVENT",
              tau          = tau_os,
              subgroup_var = "SEX:REGION")
  n_expected <- length(unique(
    interaction(grp1_os[, c("SEX", "REGION")], sep = " / ")
  ))
  expect_equal(nrow(res$by_stratum), n_expected)
})

test_that("nauc: include_overall prepends Overall row", {
  res <- nauc(grp1_os, grp2_os,
              time_var        = "TIME", event_var = "EVENT",
              tau             = tau_os,
              subgroup_var    = "REGION",
              include_overall = TRUE)
  expect_true("Overall" %in% res$by_stratum$subgroup_spec)
  expect_equal(res$by_stratum$subgroup_spec[1], "Overall")
})

test_that("nauc: aggregate equals overall nauc when subgroup_var = NULL", {
  res <- nauc(grp1_os, grp2_os,
              time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_equal(res$aggregate$nauc_aggregate, res$by_stratum$nauc)
})

test_that("nauc: small data match independently computed values", {
  res <- nauc(small1, small2, tau = 16, subgroup_var = "SEX",
              include_overall = TRUE)
  expect_equal(res$by_stratum$stratum, c("Overall", "F", "M"))
  expect_equal(res$by_stratum$nauc, c(2629 / 55296, 151 / 1152, 5 / 48),
               tolerance = 1e-12)
  expect_equal(res$aggregate$nauc_aggregate[2],
               (151 / 1152 + 5 / 48) / 2, tolerance = 1e-12)

  res <- nauc(small1, small2, tau = 16, subgroup_var = "SEX",
              include_overall = TRUE, method_int = "right")
  expect_equal(res$by_stratum$nauc, c(3139 / 55296, 191 / 1152, 31 / 384),
               tolerance = 1e-12)
})

test_that("nauc: exact integral of a hand-computed example", {
  # The curves differ by 0.5 on [10, 12) only: area 1, NAUC 1 / 20
  a <- data.frame(TIME = c(10, 20), EVENT = 1)
  b <- data.frame(TIME = c(12, 20), EVENT = 1)
  expect_equal(nauc(a, b, tau = 20)$aggregate$nauc_aggregate, 1 / 20)
  # Right-endpoint sum: 0.5 at t = 10 is given the weight 10
  expect_equal(nauc(a, b, tau = 20,
                    method_int = "right")$aggregate$nauc_aggregate, 1 / 4)
})

test_that("nauc: empty strata are left out of the weighted aggregate", {
  expect_warning(
    res <- nauc(grp1_os, grp2_no_us, tau = tau_os, subgroup_var = "REGION"),
    "stratum 'US': empty subset"
  )
  ok <- res$by_stratum[res$by_stratum$stratum != "US", ]
  expect_equal(res$aggregate$nauc_aggregate,
               sum(ok$n_total * ok$nauc) / sum(ok$n_total))
})

test_that("nauc: rows with a missing subgroup value are not counted", {
  res <- nauc(grp1_sex_na, grp2_os, tau = tau_os, subgroup_var = "SEX")
  expect_equal(sum(res$by_stratum$n_group1), nrow(grp1_os) - 10L)
})

test_that("nauc: tau warning is given once, only when tau exceeds all data", {
  expect_no_warning(nauc(grp1_os, grp2_os, subgroup_var = "REGION"))
  expect_warning(nauc(small1, small2, tau = 30), "exceeds the maximum")
})

test_that("nauc: unknown subgroup variables raise an error", {
  expect_error(nauc(small1, small2, subgroup_var = "AGE"), "not found in data")
  expect_error(nauc(small1, small2, subgroup_var = 1), "character vector")
})
