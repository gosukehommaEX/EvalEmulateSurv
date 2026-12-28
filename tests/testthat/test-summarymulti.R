emu_list <- lapply(1:3, function(s) {
  d <- gen_dummy_data(seed = s)
  d[d$TYPE == "OS", ]
})

test_that("summarymulti: metrics are the summaries of summarytable", {
  res <- summarymulti(ipd_os, emu_list, tau = tau_os, subgroup_vars = "SEX")
  expect_s3_class(res, "EvalMulti")
  each <- vapply(emu_list, function(d) {
    x <- summarytable(ipd_os, d, tau = tau_os, subgroup_vars = "SEX")
    c(x$nauc, x$nauc_aggregate[2])
  }, numeric(4))
  got <- res$metrics[res$metrics$metric == "nauc", ]
  expect_equal(got$stratum, c("Overall", "F", "M", "[Aggregate]"))
  expect_equal(got$n_sets, rep(3L, 4))
  expect_equal(got$mean, rowMeans(each))
  expect_equal(got$sd,   apply(each, 1, sd))
  expect_equal(got$min,  apply(each, 1, min))
  expect_equal(got$max,  apply(each, 1, max))
})

test_that("summarymulti: statistics are the summaries of comparestats", {
  res  <- summarymulti(ipd_os, emu_list, times = 12, tau_rmst = 24,
                       arm_var = "GROUP", arm_ref = "2")
  each <- lapply(emu_list, function(d) {
    comparestats(ipd_os, d, times = 12, tau_rmst = 24, arm_var = "GROUP",
                 arm_ref = "2")
  })
  .col <- function(v) vapply(each, function(x) x[[v]], numeric(7))
  expect_equal(res$stats$statistic, each[[1]]$statistic)
  expect_equal(res$stats$original,  each[[1]]$est_group1)
  expect_equal(res$stats$mean,      rowMeans(.col("est_group2")))
  expect_equal(res$stats$sd,        apply(.col("est_group2"), 1, sd))
  expect_equal(res$stats$mean_diff, res$stats$mean - res$stats$original)
  expect_equal(res$stats$mean_rae,  rowMeans(.col("rae")))

  mx <- vapply(each, function(x) attr(x, "max_rae")$max_rae, numeric(4))
  expect_equal(res$max_rae$mean, rowMeans(mx))
  expect_equal(res$max_rae$max,  apply(mx, 1, max))
})

test_that("summarymulti: arm_var gives the metrics by arm", {
  res <- summarymulti(ipd_os, emu_list, tau = tau_os, subgroup_vars = "SEX",
                      arm_var = "GROUP")
  m   <- res$metrics[res$metrics$metric == "ks", ]
  expect_equal(unique(m$subgroup_spec), c("Overall", "GROUP", "SEX:GROUP"))
  expect_equal(m$stratum[m$subgroup_spec == "SEX:GROUP"],
               c("F / 1", "F / 2", "M / 1", "M / 2", "[Aggregate]"))
  by_arm <- vapply(emu_list, function(d) {
    vapply(c("1", "2"), function(g) {
      ksdist(ipd_os[ipd_os$GROUP == g, ], d[d$GROUP == g, ],
             tau = tau_os)$by_stratum$ks
    }, numeric(1))
  }, numeric(2))
  expect_equal(m$mean[m$subgroup_spec == "GROUP"],
               c(unname(rowMeans(by_arm)), mean(by_arm)))
  expect_equal(unique(res$stats$subgroup_spec), c("Overall", "SEX"))
})

test_that("summarymulti: tau defaults to the maximum over all data sets", {
  long <- transform(small2, TIME = 2 * TIME)
  res  <- summarymulti(small1, list(a = small2, b = long))
  expect_equal(attr(res, "tau"), 40)
  expect_equal(unique(res$metrics_by_set$set), c("a", "b"))
  # NAUC of the first set with the common tau
  expect_warning(ref <- nauc(small1, small2, tau = 40), "exceeds")
  first <- res$metrics_by_set[res$metrics_by_set$set == "a" &
                                res$metrics_by_set$metric == "nauc", ]
  expect_equal(first$value, ref$by_stratum$nauc)
})

test_that("summarymulti: a stratum missing in one set keeps its position", {
  no_f <- small2[small2$SEX != "F", ]
  expect_warning(
    res <- summarymulti(small1, list(no_f, small2, small2), tau = 16,
                        subgroup_vars = "SEX"),
    "fewer than the 3 data sets"
  )
  nauc_rows <- res$metrics[res$metrics$metric == "nauc", ]
  expect_equal(nauc_rows$stratum, c("Overall", "F", "M", "[Aggregate]"))
  expect_equal(nauc_rows$n_sets, c(3L, 2L, 3L, 3L))
  expect_equal(nauc_rows$sd[2], 0)
})

test_that("summarymulti: file paths are accepted, invalid lists are not", {
  paths <- file.path(tempdir(), paste0("emulated", 1:2, ".csv"))
  on.exit(unlink(paths))
  for (i in 1:2) utils::write.csv(emu_list[[i]], paths[i], row.names = FALSE)
  from_file <- summarymulti(ipd_os, paths, tau = tau_os)
  in_memory <- summarymulti(ipd_os, emu_list[1:2], tau = tau_os)
  expect_equal(from_file$metrics, in_memory$metrics)

  expect_error(summarymulti(ipd_os, emu_list[[1]]), "'data_list'")
  expect_error(summarymulti(ipd_os, emu_list[1]),   "'data_list'")
  expect_error(summarymulti(ipd_os, list(a = small1, a = small2)), "names")
})
