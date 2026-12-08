# Calculate Log Bayes Factors for Variants

Computes variant-level log Bayes factors in C++. The marginal likelihood
is integrated over the Gamma prior on the relative risk with composite
Simpson's rule, on a window around the peak of the integrand so that
variants with large counts stay accurate. Each distinct combination of
counts and prior is integrated once.

## Usage

``` r
calc_log_bf(var_case, var_contr, gamma, sigma, N1, N0)
```

## Arguments

- var_case:

  Integer vector of variant counts in cases.

- var_contr:

  Integer vector of variant counts in controls.

- gamma:

  Prior mean of the relative risk, one value per variant or a scalar.

- sigma:

  Prior rate of the relative risk, one value per variant or a scalar.

- N1:

  Total sample size in cases.

- N0:

  Total sample size in controls.

## Value

Numeric vector of log Bayes Factors.
