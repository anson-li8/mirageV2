test_that("validate_mirage_data rejects non-data.frame input", {
  expect_error(validate_mirage_data(list(a = 1), type = "gene"),
               "must be a data frame")
})

test_that("validate_mirage_data rejects missing columns", {
  bad_df <- data.frame(ID = "v1", Gene = "A", No.case = 1)
  expect_error(validate_mirage_data(bad_df, type = "gene"),
               "must contain columns")
})

test_that("validate_mirage_data rejects negative counts", {
  bad_df <- data.frame(
    ID = "v1", Gene = "A", No.case = -1, No.contr = 0, category = 1
  )
  expect_error(validate_mirage_data(bad_df, type = "gene"),
               "non-negative")
})

test_that("validate_mirage_data rejects NA values", {
  bad_df <- data.frame(
    ID = "v1", Gene = "A", No.case = NA, No.contr = 0, category = 1
  )
  expect_error(validate_mirage_data(bad_df, type = "gene"),
               "missing values")
})

test_that("validate_mirage_data rejects counts that are not whole numbers", {
  # e.g. allele frequencies passed instead of counts
  bad_df <- data.frame(
    ID = "v1", Gene = "A", No.case = 0.002, No.contr = 0, category = 1
  )
  expect_error(validate_mirage_data(bad_df, type = "gene"),
               "whole-number counts")
})

test_that("validate_mirage_data rejects empty input", {
  expect_error(validate_mirage_data(make_tiny_gene_data()[0, ], type = "gene"),
               "no rows")
})

test_that("validate_mirage_data numbers categories in sorted order", {
  dat <- make_tiny_gene_data()
  dat$category <- c(3L, 1L, 3L, 1L, 3L, 1L)
  out <- validate_mirage_data(dat, type = "gene")
  expect_equal(attr(out, "original_categories"), c(1L, 3L))
  expect_equal(out$category, c(2L, 1L, 2L, 1L, 2L, 1L))
})

test_that("validate_mirage_params rejects invalid n1/n2", {
  expect_error(
    validate_mirage_params(-1, 100, 3, 2, 0.1, 0.1, TRUE, TRUE, NULL, 100, 1e-5, 2),
    "positive"
  )
})

test_that("validate_mirage_params rejects gamma/sigma length mismatch", {
  expect_error(
    validate_mirage_params(100, 100, c(3, 2, 1), 2, 0.1, 0.1, TRUE, TRUE, NULL, 100, 1e-5, 2),
    "length 1 or match"
  )
})

test_that("validate_mirage_params requires fixed.eta when estimate.eta=FALSE", {
  expect_error(
    validate_mirage_params(100, 100, 3, 2, 0.1, 0.1, TRUE, FALSE, NULL, 100, 1e-5, 2),
    "must be provided"
  )
})

test_that("validate_mirage_params rejects starting values of 0 or 1", {
  expect_error(
    validate_mirage_params(100, 100, 3, 2, 0, 0.1, TRUE, TRUE, NULL, 100, 1e-5, 2),
    "strictly between 0 and 1"
  )
  expect_error(
    validate_mirage_params(100, 100, 3, 2, 0.1, 1, TRUE, TRUE, NULL, 100, 1e-5, 2),
    "strictly between 0 and 1"
  )
})

test_that("validate_mirage_params gives a clear error for NA arguments", {
  expect_error(
    validate_mirage_params(NA_real_, 100, 3, 2, 0.1, 0.1, TRUE, TRUE, NULL, 100, 1e-5, 2),
    "single positive number"
  )
  expect_error(
    validate_mirage_params(100, 100, 3, 2, 0.1, 0.1, TRUE, NA, NULL, 100, 1e-5, 2),
    "TRUE or FALSE"
  )
})
