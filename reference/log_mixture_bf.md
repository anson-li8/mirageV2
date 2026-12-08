# Stable log of (1 - eta) + eta \* exp(log_bf)

Stable log of (1 - eta) + eta \* exp(log_bf)

## Usage

``` r
log_mixture_bf(log_bf, eta)
```

## Arguments

- log_bf:

  Numeric vector of log Bayes factors.

- eta:

  Numeric scalar or vector with values between 0 and 1.

## Value

Numeric vector of log((1-eta) + eta \* exp(log_bf)).
