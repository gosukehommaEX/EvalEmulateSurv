test_that("km_est: returns correct list structure", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_named(res, c("km1", "km2", "tau", "t_max_obs", "time_var",
                      "event_var", "desc1", "desc2", "conf_level"))
  expect_s3_class(res$km1, "data.frame")
  expect_s3_class(res$km2, "data.frame")
  expect_named(res$km1, c("time", "surv", "var_surv", "surv_lo", "surv_hi"))
})

test_that("km_est: var_surv is non-negative", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(all(res$km1$var_surv >= 0))
  expect_true(all(res$km2$var_surv >= 0))
})

test_that("km_est: surv_lo <= surv <= surv_hi", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(all(res$km1$surv_lo <= res$km1$surv + 1e-10))
  expect_true(all(res$km1$surv    <= res$km1$surv_hi + 1e-10))
})

test_that("km_est: desc1 and desc2 have correct structure", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_named(res$desc1, c("n", "n_events", "n_censored", "event_rate",
                             "median", "ci_lower", "ci_upper"))
  expect_named(res$desc2, c("n", "n_events", "n_censored", "event_rate",
                             "median", "ci_lower", "ci_upper"))
})

test_that("km_est: desc1 counts are consistent", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_equal(res$desc1$n, nrow(grp1_os))
  expect_equal(res$desc1$n_events + res$desc1$n_censored, res$desc1$n)
  expect_equal(res$desc2$n, nrow(grp2_os))
})

test_that("km_est: event_rate is in [0, 1]", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(res$desc1$event_rate >= 0 & res$desc1$event_rate <= 1)
  expect_true(res$desc2$event_rate >= 0 & res$desc2$event_rate <= 1)
})

test_that("km_est: ci_lower <= median <= ci_upper", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  if (!is.na(res$desc1$median) && !is.na(res$desc1$ci_lower) &&
      !is.na(res$desc1$ci_upper)) {
    expect_true(res$desc1$ci_lower <= res$desc1$median + 1e-10)
    expect_true(res$desc1$median   <= res$desc1$ci_upper + 1e-10)
  }
})

test_that("km_est: agrees with survival::survfit within machine tolerance", {
  skip_if_not_installed("survival")
  d  <- grp1_os
  sf <- survival::survfit(
    survival::Surv(d$TIME, d$EVENT) ~ 1,
    data = d, conf.type = "log"
  )
  sf_times <- sf$time[sf$n.event > 0]
  sf_surv  <- sf$surv[sf$n.event > 0]
  sf_lo    <- sf$lower[sf$n.event > 0]
  sf_hi    <- sf$upper[sf$n.event > 0]

  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT",
                tau = max(d$TIME))
  km1 <- res$km1

  .eval <- function(km_df, col, t) {
    idx <- findInterval(t, km_df$time)
    if (idx == 0L) 1.0 else km_df[[col]][idx]
  }

  est_surv <- sapply(sf_times, .eval, km_df = km1, col = "surv")
  est_lo   <- sapply(sf_times, .eval, km_df = km1, col = "surv_lo")
  est_hi   <- sapply(sf_times, .eval, km_df = km1, col = "surv_hi")

  tol <- .Machine$double.eps^0.5
  expect_true(max(abs(est_surv - sf_surv)) < tol)
  expect_true(max(abs(est_lo   - sf_lo))   < tol)
  expect_true(max(abs(est_hi   - sf_hi))   < tol)
})

test_that("km_est: median agrees with survival::survfit within machine tolerance", {
  skip_if_not_installed("survival")
  d  <- grp1_os
  sf <- survival::survfit(
    survival::Surv(d$TIME, d$EVENT) ~ 1,
    data = d, conf.type = "log"
  )
  q   <- quantile(sf, probs = 0.5)
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT",
                tau = max(d$TIME))

  expect_equal(res$desc1$median,   unname(q$quantile), tolerance = 1e-10)
  expect_equal(res$desc1$ci_lower, unname(q$lower),    tolerance = 1e-10)
  expect_equal(res$desc1$ci_upper, unname(q$upper),    tolerance = 1e-10)
})

test_that("km_est: S(0) = 1 for both groups", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_equal(res$km1$surv[1], 1.0)
  expect_equal(res$km2$surv[1], 1.0)
})

test_that("km_est: survival is monotonically non-increasing", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(all(diff(res$km1$surv) <= 0))
  expect_true(all(diff(res$km2$surv) <= 0))
})

test_that("km_est: survival is in [0, 1]", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_true(all(res$km1$surv >= 0 & res$km1$surv <= 1))
  expect_true(all(res$km2$surv >= 0 & res$km2$surv <= 1))
})

test_that("km_est: tau stored correctly", {
  res <- km_est(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_equal(res$tau, tau_os)
})

test_that("km_est: warns when tau exceeds t_max_obs in both groups", {
  expect_warning(
    km_est(grp1_os, grp2_os,
           time_var = "TIME", event_var = "EVENT",
           tau = 1e6),
    regexp = "tau"
  )
})

test_that("km_est: KM estimates of the small data match exact values", {
  res <- km_est(small1, small2)
  expect_equal(res$km1$time, c(0, 2, 3, 5, 6, 8, 9, 11, 15))
  expect_equal(res$km1$surv,
               c(1, 11 / 12, 5 / 6, 20 / 27, 35 / 54, 5 / 9, 4 / 9, 1 / 3,
                 1 / 6), tolerance = 1e-12)
})

test_that("km_est: median and CI agree with survfit in small samples with ties", {
  skip_if_not_installed("survival")
  set.seed(1)
  dev <- vapply(1:400, function(i) {
    n <- sample(4:30, 1)
    d <- data.frame(TIME = ceiling(rexp(n, 0.1)), EVENT = rbinom(n, 1, 0.8))
    res <- km_est(d, d)
    k   <- unlist(res$desc1[c("median", "ci_lower", "ci_upper")])
    q <- unlist(quantile(survival::survfit(survival::Surv(TIME, EVENT) ~ 1,
                                           data = d), probs = 0.5))
    # quantile() assumes a monotone band; the upper band can increase in the
    # tail, and the first crossing returned by km_est() is not comparable then
    if (is.unsorted(rev(res$km1$surv_hi), na.rm = TRUE)) k[3] <- q[3] <- 0
    if (!identical(is.na(unname(k)), is.na(unname(q)))) return(Inf)
    max(abs(k - q), 0, na.rm = TRUE)
  }, numeric(1))
  expect_lt(max(dev), 1e-9)
})

test_that("km_est: median is the midpoint when S(t) = 0.5 over an interval", {
  d <- data.frame(TIME = 1:10, EVENT = 1)
  res <- km_est(d, d)
  expect_equal(res$desc1$median, 5.5)
  expect_equal(res$desc1$ci_upper, NA_real_)
})

test_that("km_est: the confidence band is NA where S(t) = 0", {
  d <- data.frame(TIME = 1:4, EVENT = 1)
  km1 <- km_est(d, d)$km1
  expect_equal(km1$surv[5], 0)
  expect_true(is.na(km1$surv_lo[5]) && is.na(km1$surv_hi[5]))
  expect_false(anyNA(km1$surv_hi[1:4]))
})

test_that("km_est: event indicator codings are converted or rejected", {
  ref <- km_est(small1, small2)$desc1
  d   <- small1
  d$EVENT <- factor(small1$EVENT)
  expect_equal(km_est(d, small2)$desc1, ref)
  d$EVENT <- small1$EVENT == 1
  expect_equal(km_est(d, small2)$desc1, ref)
  d$EVENT <- small1$EVENT + 1
  expect_error(km_est(d, small2), "must be coded 1 = event, 0 = censored")
  d$EVENT <- ifelse(small1$EVENT == 1, "Death", "Censored")
  expect_error(km_est(d, small2), "must be coded 1 = event, 0 = censored")
})

test_that("km_est: invalid times are rejected and missing rows removed", {
  d <- small1
  d$TIME[1] <- -1
  expect_error(km_est(d, small2), "finite and non-negative")
  d$TIME <- as.character(small1$TIME)
  expect_error(km_est(d, small2), "must be numeric")
  d$TIME <- NA_real_
  expect_error(km_est(d, small2), "no rows with non-missing")
  d <- small1
  d$TIME[1]  <- NA
  d$EVENT[2] <- NA
  expect_warning(res <- km_est(d, small2), "2 row\\(s\\)")
  expect_equal(res$desc1, km_est(small1[-(1:2), ], small2)$desc1)
})

test_that("km_est: invalid tau and conf_level are rejected", {
  expect_error(km_est(small1, small2, tau = NA_real_), "'tau'")
  expect_error(km_est(small1, small2, tau = Inf), "'tau'")
  expect_error(km_est(small1, small2, tau = 0), "'tau'")
  expect_error(km_est(small1, small2, conf_level = 1), "'conf_level'")
})
