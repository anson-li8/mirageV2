# Coerce mirage_vs_result to data frame

Coerce mirage_vs_result to data frame

## Usage

``` r
# S3 method for class 'mirage_vs_result'
as.data.frame(x, ...)
```

## Arguments

- x:

  A `mirage_vs_result` object.

- ...:

  Ignored.

## Value

A data frame of variant-level results: the columns of `full.info` and
each variant's posterior probability (`post.prob`).
