test_that("summarytable: print method runs without error (plain text)", {
  res <- summarytable(grp1_os, grp2_os,
                      time_var      = "TIME", event_var = "EVENT",
                      tau           = tau_os,
                      subgroup_vars = "REGION")
  expect_output(print(res), regexp = "EvalEmulateSurv")
})

test_that("summarytable: print method with kable = TRUE runs without error", {
  skip_if_not_installed("knitr")
  res <- summarytable(grp1_os, grp2_os,
                      time_var = "TIME", event_var = "EVENT",
                      tau = tau_os)
  expect_output(print(res, kable = TRUE, kable_format = "pipe"), "Overall")
})

test_that("print.EvalMetrics: header shows tau, CI level, and NAUC integral", {
  out <- capture.output(print(
    summarytable(small1, small2, tau = 16.5, conf_level = 0.975)
  ))
  expect_true(any(grepl("tau (NAUC/KS)  : 16.5", out, fixed = TRUE)))
  expect_true(any(grepl("97.5% CI", out, fixed = TRUE)))
  expect_true(any(grepl("NAUC integral  : exact", out, fixed = TRUE)))
})

test_that("print.EvalMetrics: a subset of the columns is printed", {
  res <- summarytable(small1, small2, tau = 16)
  expect_output(print(res[, c("stratum", "nauc")]), "0.0475")
})

test_that("print.EvalMetrics: special characters are escaped", {
  a <- transform(small1, AGE_GRP = rep(c("<65", ">=65"), 6))
  b <- transform(small2, AGE_GRP = rep(c("<65", ">=65"), 6))
  res   <- summarytable(a, b, tau = 16, subgroup_vars = "AGE_GRP")
  latex <- capture.output(print(res, kable = TRUE, kable_format = "latex"))
  expect_true(any(grepl("95\\% CI &", latex, fixed = TRUE)))
  expect_false(any(grepl("[^\\\\][%#]", latex)))
  # In an interactive session kableExtra opens the table in the Viewer instead
  # of writing it to the console, so that nothing would be captured
  old_opt <- options(kableExtra_view_html = FALSE)
  html    <- capture.output(print(res, kable = TRUE, kable_format = "html"))
  options(old_opt)
  expect_true(any(grepl("&lt;65", html, fixed = TRUE)))
})
