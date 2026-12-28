test_that("kmplot: returns a named list", {
  res <- kmplot(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_type(res, "list")
  expect_named(res, "Overall")
})

test_that("kmplot: each element is a ggplot object", {
  res <- kmplot(grp1_os, grp2_os,
                time_var = "TIME", event_var = "EVENT", tau = tau_os)
  expect_s3_class(res[["Overall"]], "gg")
})

test_that("kmplot: subgroup_var produces correctly named list element", {
  res <- kmplot(grp1_os, grp2_os,
                time_var     = "TIME", event_var = "EVENT",
                tau          = tau_os,
                subgroup_var = "REGION",
                ncol         = 3)
  expect_true("REGION" %in% names(res))
  expect_s3_class(res[["REGION"]], "gg")
})

test_that("kmplot: interaction subgroup_var produces ggplot", {
  res <- kmplot(grp1_os, grp2_os,
                time_var     = "TIME", event_var = "EVENT",
                tau          = tau_os,
                subgroup_var = "SEX:REGION",
                ncol         = 3)
  expect_s3_class(res[["SEX:REGION"]], "gg")
})

test_that("kmplot: include_overall adds Overall panel to subgroup plot", {
  res <- kmplot(grp1_os, grp2_os,
                time_var        = "TIME", event_var = "EVENT",
                tau             = tau_os,
                subgroup_var    = "SEX",
                include_overall = TRUE,
                ncol            = 2)
  p <- res[["SEX"]]
  # Check that "Overall" appears in the facet labels
  built   <- ggplot2::ggplot_build(p)
  facet_labels <- unlist(built$layout$layout[["stratum"]])
  expect_true("Overall" %in% facet_labels)
})

test_that("kmplot: multiple subgroup_var returns multiple list elements", {
  res <- kmplot(grp1_os, grp2_os,
                time_var     = "TIME", event_var = "EVENT",
                tau          = tau_os,
                subgroup_var = c("SEX", "REGION"),
                ncol         = 2)
  expect_named(res, c("SEX", "REGION"))
})

test_that("kmplot: shaded area equals tau times the annotated NAUC", {
  p    <- kmplot(small1, small2, tau = 16)[["Overall"]]
  rect <- ggplot2::layer_data(p, 1)
  area <- sum((rect$xmax - rect$xmin) * (rect$ymax - rect$ymin))
  expect_equal(area, 16 * nauc(small1, small2,
                               tau = 16)$aggregate$nauc_aggregate)
  expect_match(p$layers[[4]]$data$label, "NAUC    : 0.0475", fixed = TRUE)
})

test_that("kmplot: curves end at the last observed time of each group", {
  d <- ggplot2::layer_data(kmplot(small1, small2, tau = 16)[["Overall"]], 2)
  expect_equal(as.vector(tapply(d$x, d$group, max)), c(18, 20))
  expect_equal(as.vector(tapply(d$y, d$group, min)), c(1 / 6, 0))
})

test_that("kmplot: tau = NULL gives the same NAUC as summarytable()", {
  p   <- kmplot(grp1_os, grp2_os, subgroup_var = "REGION")[["REGION"]]
  lab <- p$layers[[4]]$data$label
  res <- summarytable(grp1_os, grp2_os, subgroup_vars = "REGION")
  val <- formatC(res$nauc[res$subgroup_spec == "REGION"], format = "f",
                 digits = 4)
  expect_equal(sub(".*NAUC    : ([0-9.]+)\n.*", "\\1", lab), val)
})

test_that("kmplot: tau is shown without rounding to an integer", {
  p <- kmplot(small1, small2, tau = 16.5)[["Overall"]]
  expect_match(p$layers[[4]]$data$label, "16.5", fixed = TRUE)
})

test_that("kmplot: no warnings, also for identical curves", {
  expect_no_warning(
    ggplot2::ggplotGrob(kmplot(grp1_os, grp2_os, tau = tau_os)[["Overall"]])
  )
  expect_no_warning(
    ggplot2::ggplotGrob(kmplot(small1, small1, tau = 16)[["Overall"]])
  )
})

test_that("kmplot: the x-axis covers a tau beyond the observed range", {
  expect_warning(p <- kmplot(small1, small2, tau = 30)[["Overall"]], "exceeds")
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("kmplot: an empty stratum is skipped and equal labels are rejected", {
  expect_warning(
    p <- kmplot(grp1_os, grp2_no_us, tau = tau_os,
                subgroup_var = "REGION")[["REGION"]],
    "Panel skipped"
  )
  expect_setequal(p$layers[[4]]$data$stratum, c("EU", "OTHERS"))
  expect_error(kmplot(small1, small2, label_group1 = "A", label_group2 = "A"),
               "must be different")
})
