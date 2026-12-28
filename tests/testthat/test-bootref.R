test_that("bootref: observed values equal those of summarytable", {
  res <- bootref(grp1_os, grp2_os, tau = tau_os, subgroup_vars = "SEX",
                 n_boot = 5, seed = 1)
  ref <- summarytable(grp1_os, grp2_os, tau = tau_os, subgroup_vars = "SEX")
  expect_s3_class(res, "EvalBoot")
  expect_equal(res$stratum, rep(c("Overall", "F", "M", "[Aggregate]"),
                                each = 3))
  for (m in c("nauc", "ks", "rmse")) {
    expect_equal(res$observed[res$metric == m],
                 c(ref[[m]], ref[[paste0(m, "_aggregate")]][2]))
  }
})

test_that("bootref: reference values equal the metrics of the redrawn data", {
  n_boot <- 20
  d2     <- small2[-(1:2), ]
  res    <- bootref(small1, d2, tau = 7, subgroup_vars = "SEX",
                    n_boot = n_boot, seed = 11, n_points = 30,
                    nauc_method_int = "right")

  # The same draws of 10 patients (F: 6, M: 4), evaluated by the exported
  # functions
  set.seed(11)
  .draw <- function(d1, n2) {
    t(replicate(n_boot, {
      d <- d1[sample.int(nrow(d1), n2, replace = TRUE), ]
      suppressWarnings(
        c(nauc(d1, d, tau = 7, method_int = "right")$by_stratum$nauc,
          ksdist(d1, d, tau = 7)$by_stratum$ks,
          rmse(d1, d, n_points = 30)$by_stratum$rmse)
      )
    }))
  }
  all_draws <- .draw(small1, 10)
  f_draws   <- .draw(small1[small1$SEX == "F", ], 6)
  m_draws   <- .draw(small1[small1$SEX == "M", ], 4)
  # NAUC is weighted by the sample sizes, K-S and RMSE are not
  w_f       <- c(12 / 22, 1 / 2, 1 / 2)
  aggregate <- sweep(f_draws, 2, w_f, "*") + sweep(m_draws, 2, 1 - w_f, "*")
  ref       <- cbind(all_draws, f_draws, m_draws, aggregate)

  expect_equal(res$boot_mean, colMeans(ref))
  expect_equal(res$boot_sd, apply(ref, 2, sd))
  expect_equal(res$boot_median, apply(ref, 2, median))
  expect_equal(res$boot_upper,
               apply(ref, 2, quantile, probs = 0.975, names = FALSE))
  expect_equal(res$percentile,
               100 * colMeans(sweep(ref, 2, res$observed + 1e-9, "<=")))
})

test_that("bootref: distribution matches the enumeration of all resamples", {
  # Expected values: all 4^4 resamples of the 4 patients, with the KM curves
  # by Efron's redistribute-to-the-right algorithm
  d1     <- data.frame(TIME = c(1, 3, 4, 6), EVENT = c(1, 0, 1, 1))
  n_boot <- 2000
  res    <- bootref(d1, d1, tau = 5, n_points = 5, n_boot = n_boot, seed = 1)
  mean_all <- c(0.14453125, 0.30126953, 0.17764137)
  sd_all   <- c(0.09619744, 0.15294691, 0.09539966)
  expect_true(all(abs(res$boot_mean - mean_all) <
                    4 * sd_all / sqrt(n_boot)))
  expect_equal(res$boot_sd, sd_all, tolerance = 0.05)
  expect_equal(res$boot_median, c(0.175, 7 / 24, 0.16770510))
})

test_that("bootref: weighted aggregates use the sample sizes", {
  d2  <- small2[-(1:2), ]
  .run <- function(method) {
    bootref(small1, d2, tau = 7, subgroup_vars = "SEX", n_boot = 3, seed = 2,
            nauc_method_avg = method, ks_method_avg = method,
            rmse_method_avg = method)
  }
  .check <- function(res, w) {
    v <- matrix(res$boot_mean[res$subgroup_spec == "SEX"], nrow = 3)
    expect_equal(v[, 3], drop(v[, 1:2] %*% w) / sum(w))
  }
  .check(.run("weighted"), c(6 + 6, 6 + 4))
  .check(.run("simple"),   c(1, 1))
})

test_that("bootref: identical data lie at the bottom of the reference", {
  res <- bootref(grp1_os, grp1_os, tau = tau_os, n_boot = 50, seed = 1)
  expect_equal(res$observed, c(0, 0, 0))
  expect_equal(res$percentile, c(0, 0, 0))
})

test_that("bootref: the seed makes the result reproducible", {
  .run <- function(seed) {
    bootref(small1, small2, tau = 16, n_boot = 10, seed = seed)$boot_mean
  }
  expect_identical(.run(3), .run(3))
  expect_false(identical(.run(3), .run(4)))
})

test_that("bootref: empty strata are skipped, invalid arguments fail", {
  expect_warning(res <- bootref(grp1_os, grp2_no_us, subgroup_vars = "REGION",
                                n_boot = 3, seed = 1), "stratum 'US'")
  expect_false("US" %in% res$stratum)
  expect_error(bootref(small1, small2, n_boot = 1), "'n_boot'")
  expect_error(bootref(small1, small2, level = 95), "'level'")
})
