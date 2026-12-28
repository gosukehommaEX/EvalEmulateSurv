res_multi <- summarymulti(small1, list(small2, small1), tau = 16,
                          subgroup_vars = "SEX", times = 8,
                          label_group1 = "Original")

test_that("print.EvalMulti: the three tables are shown", {
  out <- capture.output(print(res_multi))
  expect_true(any(grepl("Evaluation of 2 Emulated Data Sets", out)))
  # NAUC 0.0475 for small2 and 0 for small1
  expect_true(any(grepl("Overall +NAUC +2 +0.0238 +0.0336 +0.0000 +0.0475",
                        out)))
  # S(8): 5/9 for small1 and 9/16 for small2
  expect_true(any(grepl("Overall +S\\(8\\) +0.556 +2 +0.559", out)))
  expect_true(any(grepl("Maximum RAE", out)))
  expect_false(any(grepl("Arm", out)))
})

test_that("print.EvalMulti: kable formats give one table each", {
  for (fmt in c("pipe", "simple", "latex", "html")) {
    old_opt <- options(kableExtra_view_html = FALSE)
    out     <- capture.output(print(res_multi, kable = TRUE,
                                    kable_format = fmt))
    options(old_opt)
    expect_equal(sum(grepl("Evaluation of 2 Emulated Data Sets", out)), 3L)
  }
})
