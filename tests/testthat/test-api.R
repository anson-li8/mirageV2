test_that("mirage() runs on toy data and returns valid structure", {
  dat <- make_tiny_gene_data()
  res <- mirage(dat, n1 = 500, n2 = 500, verbose = FALSE)

  expect_s3_class(res, "mirage_result")
  expect_true("delta.est" %in% names(res))
  expect_true("eta.est" %in% names(res))
  expect_true("BF.PP.gene" %in% names(res))
  expect_true("BF.all" %in% names(res))
  expect_equal(nrow(res$BF.PP.gene), 3)
  expect_true(all(res$BF.PP.gene$post.prob >= 0))
  expect_true(all(res$BF.PP.gene$post.prob <= 1))
  expect_true(res$converged)
})

test_that("mirage_vs() runs on toy data and returns valid structure", {
  dat <- make_tiny_vs_data()
  res <- mirage_vs(dat, n1 = 500, n2 = 500, verbose = FALSE)

  expect_s3_class(res, "mirage_vs_result")
  expect_true("eta.est" %in% names(res))
  expect_true("full.info" %in% names(res))
  expect_true("post.prob" %in% names(res))
  expect_equal(nrow(res$post.prob), 6)
})

test_that("mirage() accepts group.index column name", {
  dat <- make_tiny_gene_data()
  names(dat)[names(dat) == "category"] <- "group.index"
  res <- mirage(dat, n1 = 500, n2 = 500, verbose = FALSE)
  expect_s3_class(res, "mirage_result")
})

test_that("mirage() works with estimate.eta=FALSE", {
  dat <- make_tiny_gene_data()
  res <- mirage(dat, n1 = 500, n2 = 500, estimate.eta = FALSE,
                fixed.eta = c(0.2, 0.8), verbose = FALSE)
  expect_s3_class(res, "mirage_result")
  expect_equal(res$eta.est$eta.est, c(0.2, 0.8))
})

test_that("p-values are NA for parameters that were fixed", {
  dat <- make_tiny_gene_data()
  fixed_eta_res <- mirage(dat, n1 = 500, n2 = 500, estimate.eta = FALSE,
                          fixed.eta = c(0.2, 0.8), verbose = FALSE)
  expect_true(all(is.na(fixed_eta_res$eta.est$eta.pvalue)))
  expect_false(is.na(fixed_eta_res$delta.est$delta.pvalue))

  fixed_delta_res <- mirage(dat, n1 = 500, n2 = 500, estimate.delta = FALSE,
                            verbose = FALSE)
  expect_true(is.na(fixed_delta_res$delta.est$delta.pvalue))
  expect_false(anyNA(fixed_delta_res$eta.est$eta.pvalue))

  vs_res <- mirage_vs(make_tiny_vs_data(), n1 = 500, n2 = 500,
                      estimate.eta = FALSE, fixed.eta = c(0.3, 0.7),
                      verbose = FALSE)
  expect_true(all(is.na(vs_res$eta.est$eta.pvalue)))
})

test_that("results do not depend on the order of input rows", {
  # Category-specific priors must stay attached to the same categories
  dat <- make_tiny_gene_data()
  reversed <- dat[rev(seq_len(nrow(dat))), ]
  res <- mirage(dat, n1 = 500, n2 = 500, gamma = c(2, 6), verbose = FALSE)
  res_rev <- mirage(reversed, n1 = 500, n2 = 500, gamma = c(2, 6),
                    verbose = FALSE)
  expect_equal(res_rev$eta.est, res$eta.est)
  expect_equal(res_rev$delta.est, res$delta.est)
})

test_that("EM non-convergence gives a warning and is recorded", {
  dat <- make_tiny_gene_data()
  expect_warning(
    res <- mirage(dat, n1 = 500, n2 = 500, max.iter = 2, verbose = FALSE),
    "did not converge"
  )
  expect_false(res$converged)
  expect_equal(res$n.iter, 2)

  expect_warning(
    res_vs <- mirage_vs(make_tiny_vs_data(), n1 = 500, n2 = 500,
                        max.iter = 2, verbose = FALSE),
    "did not converge"
  )
  expect_false(res_vs$converged)
})

test_that("the ID column is optional", {
  dat <- make_tiny_gene_data()
  dat$ID <- NULL
  expect_silent(res <- mirage(dat, n1 = 500, n2 = 500, verbose = FALSE))
  expect_equal(res$BF.all[["A"]]$ID, c("1", "2"))

  vs_dat <- make_tiny_vs_data()
  vs_dat$ID <- NULL
  expect_silent(res_vs <- mirage_vs(vs_dat, n1 = 500, n2 = 500, verbose = FALSE))
  expect_equal(res_vs$post.prob$variant, as.character(1:6))
})

test_that("mirage() handles single-gene input", {
  dat <- data.frame(
    ID = c("v1", "v2"),
    Gene = c("A", "A"),
    No.case = c(5L, 2L),
    No.contr = c(0L, 1L),
    category = c(1L, 1L),
    stringsAsFactors = FALSE
  )
  res <- mirage(dat, n1 = 1000, n2 = 1000, verbose = FALSE)
  expect_s3_class(res, "mirage_result")
  expect_equal(nrow(res$BF.PP.gene), 1)
})

test_that("mirage() handles single-variant-per-gene input", {
  dat <- data.frame(
    ID = c("v1", "v2"),
    Gene = c("A", "B"),
    No.case = c(3L, 1L),
    No.contr = c(0L, 2L),
    category = c(1L, 1L),
    stringsAsFactors = FALSE
  )
  res <- mirage(dat, n1 = 500, n2 = 500, verbose = FALSE)
  expect_s3_class(res, "mirage_result")
  expect_equal(nrow(res$BF.PP.gene), 2)
})

test_that("mirage() works on full mirage_toy dataset", {
  dat <- load_toy_gene()
  res <- mirage(dat, n1 = 4315, n2 = 4315, verbose = FALSE)
  expect_s3_class(res, "mirage_result")
  expect_gt(nrow(res$BF.PP.gene), 100)
  expect_true(all(is.finite(res$BF.PP.gene$BF)))
})
