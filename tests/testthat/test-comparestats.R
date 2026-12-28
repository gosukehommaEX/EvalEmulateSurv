test_that("comparestats: small data match independently computed values", {
  # Expected values: S(t) and RMST by Efron's redistribute-to-the-right
  # algorithm in exact rational arithmetic, the variance of the RMST as a
  # double sum of the covariance of S(u) and S(v), and the hazard ratio by a
  # golden-section search of the Efron partial likelihood
  res <- comparestats(small1, small2, times = 8, tau_rmst = 10,
                      arm_var = "SEX")
  .row <- function(arm, statistic) {
    res[res$arm == arm & res$statistic == statistic, ]
  }
  s_m    <- .row("M", "surv")
  rmst_f <- .row("F", "rmst")
  hr     <- .row("M vs F", "hr")
  z      <- qnorm(0.975)

  expect_equal(c(s_m$est_group1, s_m$est_group2), c(5 / 12, 1 / 3))
  expect_equal(c(s_m$lower_group1, s_m$lower_group2),
               c(0.1467919155, 0.1075071392), tolerance = 1e-8)
  expect_equal(c(s_m$upper_group1, s_m$upper_group2), c(1, 1))

  expect_equal(c(rmst_f$est_group1, rmst_f$est_group2), c(70 / 9, 211 / 24))
  expect_equal((rmst_f$upper_group1 - rmst_f$est_group1) / z, 1.1303883305,
               tolerance = 1e-8)
  expect_equal((rmst_f$est_group2 - rmst_f$lower_group2) / z, 0.8932456165,
               tolerance = 1e-8)

  expect_equal(c(hr$est_group1, hr$est_group2), c(1.9171527, 4.0547586),
               tolerance = 1e-6)
  expect_equal(c(hr$lower_group1, hr$lower_group2), c(0.4564243, 0.8087645),
               tolerance = 1e-5)
  expect_equal(c(hr$upper_group1, hr$upper_group2), c(8.0527589, 20.3286226),
               tolerance = 1e-5)

  # diff, RAE, and the largest RAE among the estimate and the limits
  expect_equal(rmst_f$diff, 211 / 24 - 70 / 9)
  expect_equal(rmst_f$rae, (211 / 24 - 70 / 9) / (70 / 9))
  expect_equal(hr$rae_max, (20.3286226 - 8.0527589) / 8.0527589,
               tolerance = 1e-5)
})

test_that("comparestats: tied events use the Efron method", {
  # Expected values by a golden-section search of the partial likelihood
  d  <- data.frame(TIME  = c(1, 2, 2, 2, 3, 4, 4, 5, 6, 6),
                   EVENT = c(1, 1, 1, 0, 1, 1, 1, 1, 0, 1),
                   ARM   = c("A", "B", "A", "B", "B", "A", "B", "A", "A", "B"))
  hr <- comparestats(d, d, arm_var = "ARM")
  hr <- hr[hr$statistic == "hr", ]
  expect_equal(c(hr$est_group1, hr$lower_group1, hr$upper_group1),
               c(1.1510264, 0.2826271, 4.6876679), tolerance = 1e-5)
})

test_that("comparestats: matches survival::survfit in every subgroup", {
  res <- comparestats(grp1_os, grp2_os, subgroup_vars = c("SEX", "SEX:REGION"),
                      times = c(6, 18), tau_rmst = 20, conf_level = 0.9)
  expect_equal(nrow(res), 4 * (1 + 2 + 6))
  dat <- list(grp1_os, grp2_os)
  for (g in 1:2) {
    d <- dat[[g]]
    label <- list(Overall      = rep("Overall", nrow(d)), SEX = d$SEX,
                  "SEX:REGION" = paste(d$SEX, d$REGION, sep = " / "))
    ref <- t(vapply(seq_len(nrow(res)), function(i) {
      fit <- survival::survfit(
        survival::Surv(TIME, EVENT) ~ 1, conf.int = 0.9,
        data = d[label[[res$subgroup_spec[i]]] == res$stratum[i], ]
      )
      if (res$statistic[i] == "surv") {
        s <- summary(fit, times = res$time[i])
        c(s$surv, s$lower, s$upper)
      } else {
        tab <- summary(fit, rmean = 20)$table
        if (res$statistic[i] == "median") {
          unname(tab[c("median", "0.9LCL", "0.9UCL")])
        } else {
          unname(tab["rmean"] + c(0, -1, 1) * qnorm(0.95) * tab["se(rmean)"])
        }
      }
    }, numeric(3)))
    cols <- paste0(c("est", "lower", "upper"), "_group", g)
    expect_equal(unname(as.matrix(as.data.frame(res)[, cols])), ref)
  }
})

test_that("comparestats: identical data give zero differences and errors", {
  res <- comparestats(ipd_os, ipd_os, subgroup_vars = "SEX", times = 12,
                      tau_rmst = 24, arm_var = "GROUP")
  expect_true(all(res$diff == 0))
  expect_true(all(res$rae_max == 0))
  expect_true(all(attr(res, "max_rae")$max_rae == 0))
})

test_that("comparestats: max_rae is the maximum over strata and arms", {
  res <- comparestats(ipd_os, transform(ipd_os, TIME = 1.1 * TIME),
                      subgroup_vars = "SEX", arm_var = "GROUP")
  mx  <- attr(res, "max_rae")
  expect_equal(mx$subgroup_spec, rep(c("Overall", "SEX"), each = 2))
  expect_equal(mx$statistic, rep(c("median", "hr"), 2))
  # Medians and their limits are multiplied by 1.1, and the HR is unchanged
  expect_equal(mx$max_rae, c(0.1, 0, 0.1, 0))
})

test_that("comparestats: arm_ref sets the direction of the hazard ratio", {
  hr_12 <- comparestats(ipd_os, ipd_os, arm_var = "GROUP", arm_ref = "2")
  hr_21 <- comparestats(ipd_os, ipd_os, arm_var = "GROUP")
  hr_12 <- hr_12[hr_12$statistic == "hr", ]
  hr_21 <- hr_21[hr_21$statistic == "hr", ]
  expect_equal(c(hr_12$arm, hr_21$arm), c("1 vs 2", "2 vs 1"))
  expect_equal(hr_12$est_group1, 1 / hr_21$est_group1)
  expect_equal(hr_12$lower_group1, 1 / hr_21$upper_group1)

  # The first level of a factor is the default reference
  d     <- transform(ipd_os, GROUP = factor(GROUP, levels = c("2", "1")))
  hr_fc <- comparestats(d, d, arm_var = "GROUP")
  expect_true("1 vs 2" %in% hr_fc$arm)
})

test_that("comparestats: values that are not estimable are NA", {
  a <- data.frame(TIME  = c(1, 2, 3, 4, 5, 6), EVENT = c(1, 0, 1, 0, 1, 0),
                  ARM   = rep(c("A", "B"), 3))
  # Censored at 6: S(7) and RMST(7) are not estimable; no event in arm B
  expect_warning(
    expect_warning(
      res <- comparestats(a, a, times = c(6, 7), tau_rmst = 7,
                          arm_var = "ARM"),
      "beyond the last observed time"
    ),
    "hazard ratio is NA"
  )
  b <- res[res$arm == "B", ]
  expect_equal(b$est_group1[b$time %in% 6], 1)
  expect_true(all(is.na(b$est_group1[b$time %in% 7])))
  expect_true(is.na(res$est_group1[res$statistic == "hr"]))

  # Arm A ends with an event at 5, so that S(t) = 0 and the area is known
  a_row <- res[res$arm == "A", ]
  expect_equal(a_row$est_group1[a_row$statistic == "surv"], c(0, 0))
  expect_equal(a_row$est_group1[a_row$statistic == "rmst"], 3)
  # The RAE is undefined for S(t) = 0
  expect_true(all(is.na(a_row$rae[a_row$statistic == "surv"])))
})

test_that("comparestats: a diverging hazard ratio is NA", {
  # All events of arm A come first
  a <- data.frame(TIME = 1:8, EVENT = 1, ARM = rep(c("A", "B"), each = 4))
  expect_warning(res <- comparestats(a, a, arm_var = "ARM"),
                 "hazard ratio is NA")
  expect_true(is.na(res$est_group1[res$statistic == "hr"]))
})

test_that("comparestats: empty strata and arms are skipped with a warning", {
  expect_warning(res <- comparestats(grp1_os, grp2_no_us,
                                     subgroup_vars = "REGION"),
                 "stratum 'US'")
  expect_false("US" %in% res$stratum)

  no_f1 <- ipd_os[!(ipd_os$SEX == "F" & ipd_os$GROUP == "1"), ]
  expect_warning(res <- comparestats(ipd_os, no_f1, subgroup_vars = "SEX",
                                     arm_var = "GROUP"),
                 "stratum 'F', arm '1'")
  expect_equal(res$arm[res$stratum == "F"], "2")
})

test_that("comparestats: invalid arguments raise errors", {
  expect_error(comparestats(ipd_os, ipd_os, times = -1), "'times'")
  expect_error(comparestats(ipd_os, ipd_os, tau_rmst = c(1, 2)), "'tau_rmst'")
  expect_error(comparestats(ipd_os, ipd_os, arm_var = "ARM"), "'arm_var'")
  expect_error(comparestats(ipd_os, ipd_os, arm_var = "GROUP",
                            subgroup_vars = "SEX:GROUP"), "'arm_var'")
  expect_error(comparestats(ipd_os, ipd_os, arm_var = "TYPE"),
               "at least two")
  expect_error(comparestats(ipd_os, ipd_os, arm_var = "GROUP",
                            arm_ref = "3"), "'arm_ref'")
  expect_error(comparestats(ipd_os, ipd_os, conf_level = 95), "'conf_level'")
})
