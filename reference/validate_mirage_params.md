# Validate MIRAGE EM Algorithm Parameters

Validate MIRAGE EM Algorithm Parameters

## Usage

``` r
validate_mirage_params(
  n1,
  n2,
  gamma,
  sigma,
  eta.init,
  delta.init,
  estimate.delta,
  estimate.eta,
  fixed.eta,
  max.iter,
  tol,
  num_categories,
  type = "gene"
)
```

## Arguments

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

- num_categories:

  Number of variant categories (K).

- type:

  Either "gene" or "vs".

## Value

`TRUE`, invisibly. An error is raised for any invalid argument.
