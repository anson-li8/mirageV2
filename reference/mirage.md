# mirage: MIxture model based Rare variant Analysis on GEnes

Gene-level rare variant association test using a Bayesian mixture model.

## Usage

``` r
mirage(
  data,
  n1,
  n2,
  gamma = 3,
  sigma = 2,
  eta.init = 0.1,
  delta.init = 0.1,
  estimate.delta = TRUE,
  estimate.eta = TRUE,
  fixed.eta = NULL,
  max.iter = 10000L,
  tol = 1e-05,
  verbose = TRUE
)
```

## Arguments

- data:

  Data frame with columns Gene, No.case, No.contr and category, plus an
  optional ID column (rows are numbered when it is missing).
  `group.index` is accepted in place of `category`, and counts must be
  whole numbers. Categories are ordered by their sorted labels (level
  order for a factor), and vectors given to `gamma`, `sigma` and
  `fixed.eta` follow that order.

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

- delta.init:

  Initial value for proportion of risk genes, strictly between 0 and 1.
  It is the fixed value when `estimate.delta = FALSE`.

- estimate.delta:

  Logical. Whether to estimate delta.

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

An object of class `mirage_result`, a list with:

- delta.est:

  Data frame with the estimated proportion of risk genes (`delta.est`)
  and its p-value (`delta.pvalue`).

- eta.est:

  Data frame with one row per category: the estimated proportion of risk
  variants (`eta.est`) and its p-value (`eta.pvalue`).

- BF.PP.gene:

  Data frame with each gene's Bayes factor (`BF`) and posterior
  probability of being a risk gene (`post.prob`).

- BF.all:

  List with one data frame per gene, holding the variant counts and
  Bayes factors (`var.BF`, `log_var.BF`).

- converged:

  Whether EM converged.

- n.iter:

  Number of EM iterations used.

- original_categories:

  Category labels, in the order used above.

- call:

  The matched call.

## Details

P-values come from likelihood ratio tests, as in the original 'mirage'.
`delta.pvalue` tests delta = 0 with 1 + K degrees of freedom (1 when eta
is fixed), and each `eta.pvalue` tests eta = 0 for one category with 1
degree of freedom. A p-value is `NA` when its parameter was fixed
instead of estimated. A warning is given if EM does not converge within
`max.iter` iterations.

## Examples

``` r
toy <- data.frame(
  ID = c("v1", "v2", "v3", "v4"),
  Gene = c("A", "A", "B", "B"),
  No.case = c(3L, 1L, 0L, 2L),
  No.contr = c(1L, 0L, 2L, 0L),
  category = c(1L, 2L, 1L, 2L)
)
mirage(toy, n1 = 500, n2 = 500, verbose = FALSE)
#> ── MIRAGE Gene-Level Analysis Result ───────────────────────────────────────────
#> Number of genes analyzed: 2
#> Number of variant categories: 2
#> Estimated proportion of risk genes (delta): 1
#> EM converged in 115 iterations.
#> 
#> ── Category-specific risk proportions (eta) ────────────────────────────────────
#>  category      eta.est eta.pvalue
#>         1 0.0001946437  1.0000000
#>         2 1.0000000000  0.1323021
#> 
#> ── Top 5 Genes by Posterior Probability ────────────────────────────────────────
#>  Gene       BF post.prob
#>     B 2.137230         1
#>     A 1.452247         1
```
