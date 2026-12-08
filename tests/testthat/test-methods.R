test_that("print() and summary() write results to standard output", {
  res <- mirage(make_tiny_gene_data(), n1 = 500, n2 = 500, verbose = FALSE)

  # Lines sent as messages would be missing from capture.output()
  expect_no_message(out <- capture.output(print(res)))
  expect_match(out, "Estimated proportion of risk genes (delta)", fixed = TRUE,
               all = FALSE)
  expect_match(out, "EM converged in", fixed = TRUE, all = FALSE)

  expect_no_message(out <- capture.output(summary(res, n_top = 2)))
  expect_match(out, "Delta (prop. risk genes)", fixed = TRUE, all = FALSE)
  expect_match(out, "Top 2 genes", fixed = TRUE, all = FALSE)
})

test_that("summary() says when delta was fixed", {
  res <- mirage(make_tiny_gene_data(), n1 = 500, n2 = 500,
                estimate.delta = FALSE, verbose = FALSE)
  expect_match(capture.output(summary(res)), "(fixed)", fixed = TRUE,
               all = FALSE)
})

test_that("print() reports when EM did not converge", {
  res <- suppressWarnings(
    mirage(make_tiny_gene_data(), n1 = 500, n2 = 500, max.iter = 2,
           verbose = FALSE)
  )
  expect_match(capture.output(print(res)), "did not converge", fixed = TRUE,
               all = FALSE)
})

test_that("print() and summary() work for variant-set results", {
  res <- mirage_vs(make_tiny_vs_data(), n1 = 500, n2 = 500, verbose = FALSE)

  expect_no_message(out <- capture.output(print(res)))
  expect_match(out, "Number of variants analyzed: 6", fixed = TRUE, all = FALSE)

  expect_no_message(out <- capture.output(summary(res, n_top = 3)))
  expect_match(out, "Top 3 variants", fixed = TRUE, all = FALSE)
})

test_that("tidy() and as.data.frame() return one row per gene or variant", {
  res <- mirage(make_tiny_gene_data(), n1 = 500, n2 = 500, verbose = FALSE)
  expect_named(tidy(res), c("gene", "bf", "post.prob"))
  expect_equal(nrow(as.data.frame(res)), 3)

  res_vs <- mirage_vs(make_tiny_vs_data(), n1 = 500, n2 = 500, verbose = FALSE)
  expect_named(tidy(res_vs), c("variant", "bf", "post.prob", "category"))
  df <- as.data.frame(res_vs)
  expect_equal(nrow(df), 6)
  expect_equal(df$post.prob, res_vs$post.prob$post.prob)
})
