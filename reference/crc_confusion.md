# Confusion Matrix Describing Misclassification

An example confusion matrix describing the misclassification mechanism
of a categorical variable with two categories: `"a"` and `"b"`.

## Usage

``` r
crc_confusion
```

## Format

A numeric \\2 \times 2\\ `matrix` with rows corresponding to the true
categories and columns to the observed categories (dimension names
`true` and `observed`). Each row sums to 1. For example,
`crc_confusion["a", "b"]` is the probability of observing `"b"` when the
true category is `"a"`.

## Note

This confusion matrix was used in the data-generating mechanism of
[crc_example](https://ojalab.ue.poznan.pl/misclassCRC/reference/crc_example.md).

## Examples

``` r
crc_confusion
#>     observed
#> true   a   b
#>    a 0.9 0.1
#>    b 0.2 0.8
```
