library(misclassCRC)

data <- data.frame(
  source_1 = rep(c(1L, 0L, 0L, 1L, 1L, 0L), 4L),
  source_2 = rep(c(0L, 1L, 0L, 1L, 0L, 1L), 4L),
  source_3 = rep(c(0L, 0L, 1L, 0L, 1L, 1L), 4L),
  group = rep(c("b", "a", "a"), 8L),
  outcome = rep(c(1, 2, 3, 10, 2, 14), 4L)
)

fit_levels <- function(data, outcome = TRUE) {
  crc_fit(
    data,
    captures = ~ source_1 + source_2 + source_3,
    capture_formula = ~ source_1 + source_2 + source_3 + group,
    outcome = if (outcome) "outcome" else NULL,
    outcome_formula = if (outcome) ~ group else NULL,
    outcome_dist = "ztpois"
  )
}

expect_same_estimates <- function(fit, reference) {
  expect_equal(fit$em_fit$capture_fit$coefficients,
    reference$em_fit$capture_fit$coefficients)
  expect_equal(fit$em_fit$outcome_fit$coefficients,
    reference$em_fit$outcome_fit$coefficients)
  prediction <- predict(fit, ~ group)
  expected <- predict(reference, ~ group)
  expect_equal(prediction$population_size, expected$population_size)
  expect_equal(prediction$outcome_total, expected$outcome_total)
  expect_equal(prediction$by_groups, expected$by_groups)
}

# A factor with an unused level gives the same estimates as after droplevels()
unused <- data
unused$group <- factor(unused$group, levels = c("a", "b", "unused"))
dropped <- droplevels(unused)

for (outcome in c(TRUE, FALSE)) {
  fit <- fit_levels(unused, outcome)
  expect_true(fit$em_fit$converged)
  expect_equal(levels(fit$model_matrices$capture$cells$group), c("a", "b"))
  expect_same_estimates(fit, fit_levels(dropped, outcome))
}

# A character covariate whose first value is not first in alphabetical order
# gives the same estimates as the equivalent factor covariate
as_factor <- data
as_factor$group <- factor(as_factor$group, levels = c("a", "b"))

character_fit <- fit_levels(data)
expect_equal(levels(character_fit$model_matrices$states$data$group), c("a", "b"))
expect_same_estimates(character_fit, fit_levels(as_factor))
