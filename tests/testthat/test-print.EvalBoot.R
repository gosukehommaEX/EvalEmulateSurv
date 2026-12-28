res_boot <- bootref(small1, small2, tau = 16, subgroup_vars = "SEX",
                    n_boot = 10, seed = 1, label_group1 = "Original",
                    label_group2 = "Emulated")

test_that("print.EvalBoot: header and observed values are shown", {
  out <- capture.output(print(res_boot))
  expect_true(any(grepl("Original vs 10 random draws from Original", out)))
  expect_true(any(grepl("95% range", out, fixed = TRUE)))
  expect_true(any(grepl("Overall +NAUC +0.0475", out)))
  expect_true(any(grepl("[Aggregate]", out, fixed = TRUE)))
})

test_that("print.EvalBoot: kable formats and subsets of columns", {
  for (fmt in c("pipe", "simple", "latex", "html")) {
    old_opt <- options(kableExtra_view_html = FALSE)
    out     <- capture.output(print(res_boot, kable = TRUE,
                                    kable_format = fmt))
    options(old_opt)
    expect_true(any(grepl("0.0475", out, fixed = TRUE)))
  }
  latex <- capture.output(print(res_boot, kable = TRUE,
                                kable_format = "latex"))
  expect_false(any(grepl("[^\\\\][%#]", latex)))
  expect_output(print(res_boot[, c("metric", "observed")]), "nauc")
})
