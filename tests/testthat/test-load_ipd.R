test_that("load_ipd: accepts data.frame and returns data.frame", {
  out <- load_ipd(grp1_os)
  expect_s3_class(out, "data.frame")
  expect_false(inherits(out, "tbl_df"))
})

test_that("load_ipd: accepts tibble and returns data.frame", {
  skip_if_not_installed("dplyr")
  tbl <- dplyr::as_tibble(grp1_os)
  out <- load_ipd(tbl)
  expect_s3_class(out, "data.frame")
  expect_false(inherits(out, "tbl_df"))
})

test_that("load_ipd: accepts csv file path", {
  tmp <- tempfile(fileext = ".csv")
  write.csv(grp1_os, tmp, row.names = FALSE)
  out <- load_ipd(tmp)
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), nrow(grp1_os))
  unlink(tmp)
})

test_that("load_ipd: accepts single-object RData file", {
  tmp <- tempfile(fileext = ".RData")
  grp1_save <- grp1_os
  save(grp1_save, file = tmp)
  out <- load_ipd(tmp)
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), nrow(grp1_os))
  unlink(tmp)
})

test_that("load_ipd: multi-object RData requires rdata_object", {
  tmp <- tempfile(fileext = ".RData")
  obj_a <- grp1_os
  obj_b <- grp2_os
  save(obj_a, obj_b, file = tmp)
  expect_error(load_ipd(tmp), regexp = "rdata_object")
  out <- load_ipd(tmp, rdata_object = "obj_a")
  expect_s3_class(out, "data.frame")
  unlink(tmp)
})

test_that("load_ipd: errors on non-existent file", {
  expect_error(load_ipd("no_such_file.csv"), regexp = "not found")
})

test_that("load_ipd: errors on unsupported extension", {
  tmp <- tempfile(fileext = ".xlsx")
  file.create(tmp)
  expect_error(load_ipd(tmp), regexp = "Unsupported")
  unlink(tmp)
})
