The `misclassCRC` R Package
================

<!-- badges: start -->

[![R-CMD-check](https://github.com/OJALAB/misclassCRC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/OJALAB/misclassCRC/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

## Installation

To install the development version from GitHub, you can use the `pak`
package.

``` r
# install.packages("pak") # uncomment if needed
pak::pkg_install("OJALAB/misclassCRC")
```

## Overview

The `misclassCRC` R package provides a capture-recapture approach for
estimating the size of a population and the total of a count outcome by
combining several linked data sources. The models fitted by the package
may include latent classes (see [Baffour et al.,
2021](https://doi.org/10.2478/jos-2021-0030)) and correct for
misclassification of categorical covariates using known (in practice,
usually previously estimated) confusion matrices. The outcome follows a
zero-truncated Poisson or negative binomial distribution and may be
missing, right-censored, or interval-censored (see [Brännäs,
1992](https://doi.org/10.2307/2349006)).

## Example

We load the package.

``` r
library(misclassCRC)
```

### Data

The package contains a simulated dataset, called `crc_example`, with a
misclassified variable and a censored outcome. It has 4,185 rows and the
following columns:

- `source_1` – capture indicator for Source 1 (1 if the unit was
  captured, 0 otherwise),
- `source_2` – capture indicator for Source 2 (1 if the unit was
  captured, 0 otherwise),
- `source_3` – capture indicator for Source 3 (1 if the unit was
  captured, 0 otherwise),
- `group_misclass` – observed category (`"a"` or `"b"`) of the
  categorical variable group subject to misclassification,
- `lower` – the lower bound of the outcome variable,
- `upper` – the upper bound of the outcome variable, either `Inf` (right
  censoring) or equal to `lower` (an exactly observed outcome).

``` r
head(crc_example)
#>   source_1 source_2 source_3 group_misclass lower upper
#> 1        1        1        0              a     1     1
#> 2        1        1        0              a     1     1
#> 3        0        1        0              a     2     2
#> 4        1        1        0              a     3     3
#> 5        1        1        1              a     1     1
#> 6        1        1        1              b     2   Inf
```

The dataset was generated from a population of 5,000 units with an
outcome total of 19,761. Each unit belongs to one of two latent classes.
The numbers of units and the outcome totals by group and class are
summarized in the following table.

| **Group** | **Class** | **No. of units** | **Outcome total** |
|:----------|:----------|-----------------:|------------------:|
| `"a"`     | 1         |            1,595 |             3,690 |
| `"a"`     | 2         |              391 |               909 |
| `"b"`     | 1         |            1,072 |             5,419 |
| `"b"`     | 2         |            1,942 |             9,743 |

The misclassification mechanism in the example data follows the
confusion matrix `crc_confusion` (also included in the package). For
example, `crc_confusion["a", "b"]` is the probability of observing `"b"`
when the true category is `"a"`.

``` r
crc_confusion
#>     observed
#> true   a   b
#>    a 0.9 0.1
#>    b 0.2 0.8
```

In practice, the confusion matrix is usually unknown and must be
estimated (e.g., based on a validation sample) before fitting a
capture-recapture model.

### Model

We can use the `crc_fit()` function to fit a capture-recapture model
with two latent classes, misclassification correction, and a potentially
censored outcome. We assume that the latent class interacts with the
group and the capture histories, but the group does not influence the
capture histories directly (which is true in this case; see the
documentation of `crc_example`). Moreover, we assume no interactions
between the sources. Hence, the `capture_formula` argument of
`crc_fit()` is
`capture_formula = ~ (source_1 + source_2 + source_3) * .latent + group_misclass * .latent`.

In the example dataset, the outcome variable follows a zero-truncated
Poisson distribution and depends only on group, so
`outcome_dist = "ztpois"` and `outcome_formula = ~ group_misclass`.

We fit the model.

``` r
set.seed(42) # seed for reproducibility

fit <- crc_fit(
  data = crc_example,
  captures = ~ source_1 + source_2 + source_3,
  capture_formula = ~ (source_1 + source_2 + source_3) *
    .latent +
    group_misclass * .latent,
  outcome = c(lower = "lower", upper = "upper"),
  outcome_formula = ~ group_misclass,
  outcome_dist = "ztpois",
  misclass = list(group_misclass = list(matrix = crc_confusion)),
  latent_classes = 2
)
fit
#> Capture-recapture model fit
#> 
#> Observed units:          4,185
#> Capture sources:         source_1, source_2, source_3
#> Latent classes:          2
#> Misclassified variables: group_misclass
#> Outcome distribution:    zero-truncated Poisson
#> EM algorithm:            converged after 1,355 iterations
```

The `crc_fit()` function returns an object of class `"crc_fit"`, to
which we can also apply a `summary()` method (omitted here).

### Predictions

Predictions of the population size and the outcome total are obtained
with the `predict()` method. To obtain estimates for categories of the
group variable and the latent classes, we specify
`by = ~ group_misclass + .latent`. Here, after the misclassification
correction, `group_misclass` refers to the true group.

``` r
pred <- predict(fit, by = ~ group_misclass + .latent)
summary(pred)
#> Capture-recapture prediction summary
#> 
#> Overall estimates:
#>   Population size:         4,994
#>   Outcome total:           19,737
#>   Mean outcome per unit:   3.952
#> 
#> Grouped estimates:
#>   Grouping variables:      group_misclass, .latent
#>   Groups:                  4
#>    group_misclass .latent population_size population_share outcome_total
#>            <fctr>  <fctr>           <num>            <num>         <num>
#> 1:              a       1          1511.7          0.30269          3446
#> 2:              b       1           869.5          0.17411          4352
#> 3:              a       2           455.7          0.09125          1048
#> 4:              b       2          2157.2          0.43194         10892
#>    outcome_share mean_outcome
#>            <num>        <num>
#> 1:       0.17457        2.279
#> 2:       0.22048        5.004
#> 3:       0.05308        2.299
#> 4:       0.55186        5.049
```

The estimated population size (4,994) and outcome total (19,737) are
close to the true values (5,000 and 19,761). Notice that, in general,
the labeling of latent classes does not have to match the class numbers
in the table above.

## Funding

Work on this package is supported by the OPUS 27 grant no.
2024/53/B/HS4/01580, funded by the National Science Centre in Poland.

## Use of AI Tools

Some elements of the package were designed with the support of Codex by
OpenAI and Claude Code by Anthropic.

## References

Baffour, B., Brown, J. J., and Smith, P. W. F. (2021). Latent class
analysis for estimating an unknown population size – with application to
censuses. *Journal of Official Statistics*, *37*(3), 673–697.
<https://doi.org/10.2478/jos-2021-0030>

Brännäs, K. (1992). Limited dependent Poisson regression. *Journal of
the Royal Statistical Society. Series D (The Statistician)*, *41*(4),
413–423. <https://doi.org/10.2307/2349006>

Struzik, A. (2026). [Estimation of job vacancy statistics under
misclassification and missing data using
capture-recapture](https://github.com/OJALAB/misclassCRC/blob/main/references/Struzik-RSS-2026.pdf).
Royal Statistical Society 2026 International Conference, Bournemouth,
United Kingdom.
