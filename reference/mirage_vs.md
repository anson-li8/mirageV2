# mirage_vs: Variant-set level analysis

Variant-level rare variant association test using a Bayesian mixture
model.

## Usage

``` r
mirage_vs(
  data,
  n1,
  n2,
  gamma = 3,
  sigma = 2,
  eta.init = 0.1,
  estimate.eta = TRUE,
  fixed.eta = NULL,
  max.iter = 10000L,
  tol = 1e-05,
  verbose = TRUE
)
```

## Arguments

- data:

  Data frame with columns No.case, No.contr and category, plus an
  optional ID column (rows are numbered when it is missing).
  `group.index` is accepted in place of `category`, and counts must be
  whole numbers. Categories are ordered as in
  [`mirage()`](https://anson-li8.github.io/mirageV2/reference/mirage.md).

- n1:

  Sample size in cases.

- n2:

  Sample size in controls.

- gamma:

  Prior mean of the relative-risk parameter. Scalar or length-K vector.

- sigma:

  Prior rate of the relative-risk parameter. Scalar or length-K vector.
  The Gamma prior has shape gamma \* sigma and scale 1 / sigma.

- eta.init:

  Initial value for proportion of risk variants, strictly between 0 and
  1.

- estimate.eta:

  Logical. Whether to estimate eta.

- fixed.eta:

  Numeric vector of fixed eta values, one per category (required when
  `estimate.eta = FALSE`).

- max.iter:

  Maximum EM iterations.

- tol:

  Convergence tolerance. EM stops when the summed absolute change in eta
  (and delta, when estimated) between iterations falls below `tol`.

- verbose:

  Logical. Print progress messages.

## Value

An object of class `mirage_vs_result`, a list with:

- eta.est:

  Data frame with one row per category: the estimated proportion of risk
  variants (`eta.est`) and its p-value (`eta.pvalue`).

- full.info:

  Data frame with the variant counts, categories and Bayes factors
  (`var.BF`, `log_var.BF`).

- post.prob:

  Data frame with each variant's Bayes factor (`BF`) and posterior
  probability of being a risk variant (`post.prob`).

- converged:

  Whether EM converged.

- n.iter:

  Number of EM iterations used.

- original_categories:

  Category labels, in the order used above.

- call:

  The matched call.

## Details

Each `eta.pvalue` is a likelihood ratio test of eta = 0 for one
category, with 1 degree of freedom. The p-values are `NA` when
`estimate.eta = FALSE`. A warning is given if EM does not converge
within `max.iter` iterations.

## Examples

``` r
toy <- data.frame(
  ID = c("v1", "v2", "v3", "v4"),
  No.case = c(3L, 1L, 0L, 2L),
  No.contr = c(1L, 0L, 2L, 0L),
  category = c(1L, 2L, 1L, 2L)
)
mirage_vs(toy, n1 = 500, n2 = 500, verbose = FALSE)
#> ── MIRAGE Variant-Set Analysis Result ──────────────────────────────────────────
#> Number of variants analyzed: 4
#> Number of variant categories: 2
#> EM converged in 119 iterations.
#> 
#> ── Category-specific risk proportions (eta) ────────────────────────────────────
#>  category      eta.est eta.pvalue
#>         1 0.0001999947  1.0000000
#>         2 1.0000000000  0.1323021
```
