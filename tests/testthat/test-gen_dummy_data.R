test_that("gen_dummy_data: returns correct structure", {
  d <- gen_dummy_data(seed = 1)
  expect_s3_class(d, "data.frame")
  expect_named(d, c("ID", "GROUP", "TYPE", "TIME", "EVENT", "SEX", "REGION"))
})

test_that("gen_dummy_data: correct number of rows", {
  d <- gen_dummy_data(n_drug = 50, n_control = 60, seed = 1)
  # (50 + 60) * 2 endpoints = 220 rows
  expect_equal(nrow(d), 220L)
})

test_that("gen_dummy_data: GROUP levels are 1 and 2", {
  d <- gen_dummy_data(seed = 1)
  expect_setequal(unique(d$GROUP), c("1", "2"))
})

test_that("gen_dummy_data: TYPE levels are OS and PFS", {
  d <- gen_dummy_data(seed = 1)
  expect_setequal(unique(d$TYPE), c("OS", "PFS"))
})

test_that("gen_dummy_data: TIME is strictly positive", {
  d <- gen_dummy_data(seed = 1)
  expect_true(all(d$TIME > 0))
})

test_that("gen_dummy_data: EVENT is 0 or 1", {
  d <- gen_dummy_data(seed = 1)
  expect_true(all(d$EVENT %in% c(0L, 1L)))
})

test_that("gen_dummy_data: SEX levels are M and F", {
  d <- gen_dummy_data(seed = 1)
  expect_true(all(d$SEX %in% c("M", "F")))
})

test_that("gen_dummy_data: REGION levels are US, EU, OTHERS", {
  d <- gen_dummy_data(seed = 1)
  expect_true(all(d$REGION %in% c("US", "EU", "OTHERS")))
})

test_that("gen_dummy_data: reproducible with same seed", {
  d1 <- gen_dummy_data(seed = 99)
  d2 <- gen_dummy_data(seed = 99)
  expect_identical(d1, d2)
})

test_that("gen_dummy_data: covariates consistent within patient across endpoints", {
  d <- gen_dummy_data(seed = 42)
  # For each ID x GROUP, SEX and REGION should be identical across OS and PFS
  os_cov  <- d[d$TYPE == "OS",  c("ID", "GROUP", "SEX", "REGION")]
  pfs_cov <- d[d$TYPE == "PFS", c("ID", "GROUP", "SEX", "REGION")]
  merged  <- merge(os_cov, pfs_cov,
                   by = c("ID", "GROUP"), suffixes = c("_os", "_pfs"))
  expect_true(all(merged$SEX_os    == merged$SEX_pfs))
  expect_true(all(merged$REGION_os == merged$REGION_pfs))
})

test_that("gen_dummy_data: invalid arguments are rejected", {
  expect_error(gen_dummy_data(n_drug = 0), "'n_drug'")
  expect_error(gen_dummy_data(rate_os_drug = -1), "'rate_os_drug'")
  expect_error(gen_dummy_data(event_prob = 2), "'event_prob'")
  expect_error(gen_dummy_data(sex_prob = 1), "'sex_prob'")
  expect_error(gen_dummy_data(region_prob = c(1, 1)), "'region_prob'")
})
