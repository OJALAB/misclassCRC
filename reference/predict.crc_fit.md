# Predict Population Size and Outcome Total

Computes estimates of the population size and, when an outcome model was
fitted, the outcome total from a fitted capture-recapture model, either
for the whole population or for subpopulations defined by categorical
variables or latent classes.

## Usage

``` r
# S3 method for class 'crc_fit'
predict(object, by = NULL, ...)
```

## Arguments

- object:

  An object of class `"crc_fit"`.

- by:

  `NULL` or a one-sided formula with grouping variables joined by `+`,
  e.g., `~ group` or `~ group + .latent`. Grouping variables must be
  categorical variables from `capture_formula` other than capture
  indicators, and `.latent` requires `latent_classes > 1`.

- ...:

  Additional arguments. Currently unused.

## Value

An object of class `"crc_pred"`, i.e., a list with the following
components:

- `population_size` – the estimated population size,

- `outcome_total` – the estimated outcome total (or `NULL` when no
  outcome model was fitted),

- `by_groups` – a `data.table` with one row per group, containing the
  grouping variables and the grouped estimates (or `NULL` when
  `by = NULL`).

## See also

Other fitting functions:
[`crc_fit()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/crc_fit.md),
[`print.crc_fit()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/print.crc_fit.md),
[`print.summary.crc_fit()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/print.summary.crc_fit.md),
[`summary.crc_fit()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/summary.crc_fit.md)

Other prediction functions:
[`print.crc_pred()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/print.crc_pred.md),
[`print.summary.crc_pred()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/print.summary.crc_pred.md),
[`summary.crc_pred()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/summary.crc_pred.md)

## Examples

``` r
set.seed(123)
N <- 1000
population <- data.frame(
  source_1 = rbinom(N, 1, 0.5),
  source_2 = rbinom(N, 1, 0.4),
  source_3 = rbinom(N, 1, 0.3),
  group = sample(c("a", "b"), N, replace = TRUE)
)
population$outcome <- 1 + rpois(N, ifelse(population$group == "a", 1, 3))

# Keep only the captured units and right-censor outcomes as "5 or more"
sources <- c("source_1", "source_2", "source_3")
data <- population[rowSums(population[, sources]) > 0, ]
data$lower <- pmin(data$outcome, 5)
data$upper <- ifelse(data$outcome >= 5, Inf, data$outcome)

# Fit a capture-recapture model
fit <- crc_fit(
  data,
  captures = ~ source_1 + source_2 + source_3,
  capture_formula = ~ source_1 + source_2 + source_3 + group,
  outcome = c(lower = "lower", upper = "upper"),
  outcome_formula = ~ group
)

prediction <- predict(fit, by = ~ group)
prediction
#> Capture-recapture prediction
#> 
#> Population size:         1,020
#> Outcome total:           3,040
#> Grouping variables:      group
#> Groups:                  2
#> 
#> Grouped estimates:
#>     group population_size outcome_total
#>    <fctr>           <num>         <num>
#> 1:      a           499.0         980.7
#> 2:      b           520.9        2059.5
summary(prediction)
#> Capture-recapture prediction summary
#> 
#> Overall estimates:
#>   Population size:         1,020
#>   Outcome total:           3,040
#>   Mean outcome per unit:   2.981
#> 
#> Grouped estimates:
#>   Grouping variables:      group
#>   Groups:                  2
#>     group population_size population_share outcome_total outcome_share
#>    <fctr>           <num>            <num>         <num>         <num>
#> 1:      a           499.0           0.4893         980.7        0.3226
#> 2:      b           520.9           0.5107        2059.5        0.6774
#>    mean_outcome
#>           <num>
#> 1:        1.965
#> 2:        3.954

# True values for comparison
c(population_size = N, outcome_total = sum(population$outcome))
#> population_size   outcome_total 
#>            1000            2937 
tapply(population$outcome, population$group, sum)
#>    a    b 
#>  974 1963 
```
