res_stats <- comparestats(small1, small2, times = 8, tau_rmst = 10,
                          arm_var = "SEX", label_group1 = "Original",
                          label_group2 = "Emulated")

test_that("print.EvalStats: estimates, differences, and errors are shown", {
  out <- capture.output(print(res_stats, digits = 2))
  expect_true(any(grepl("Original +Emulated +Diff", out)))
  # RMST(10) of F: 70/9 = 7.78 and 211/24 = 8.79
  row <- grep("F +RMST\\(10\\)", out, value = TRUE)
  expect_match(row, "7.78 [5.56, 9.99]", fixed = TRUE)
  expect_match(row, "8.79 [7.04, 10.54]", fixed = TRUE)
  expect_match(row, "1.01   13.0", fixed = TRUE)
  expect_true(any(grepl("^  HR +152.4$", out)))
})

test_that("print.EvalStats: the arm column is dropped without arm_var", {
  out <- capture.output(print(comparestats(small1, small2)))
  expect_false(any(grepl("Arm", out)))
})

test_that("print.EvalStats: kable formats and subsets of columns", {
  for (fmt in c("pipe", "simple", "latex", "html")) {
    old_opt <- options(kableExtra_view_html = FALSE)
    out     <- capture.output(print(res_stats, kable = TRUE,
                                    kable_format = fmt))
    options(old_opt)
    expect_true(any(grepl("RMST(10)", out, fixed = TRUE)))
  }
  expect_output(print(res_stats[, c("arm", "rae")]), "M vs F")
  capture.output(ret <- withVisible(print(res_stats)))
  expect_false(ret$visible)
  expect_identical(ret$value, res_stats)
})
