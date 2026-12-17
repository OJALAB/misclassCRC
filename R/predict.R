#' Predict Population Size and Outcome Total
#' 
#' Computes estimates of the population size and,
#' when an outcome model was fitted, the outcome total from
#' a fitted capture-recapture model, either for the whole population
#' or for subpopulations defined by categorical variables or latent classes.
#' 
#' @param object An object of class `"crc_fit"`.
#' @param by `NULL` or a one-sided formula with grouping variables joined by
#' `+`, e.g., `~ group` or `~ group + .latent`. Grouping variables must be
#' categorical variables from `capture_formula` other than capture indicators,
#' and `.latent` requires `latent_classes > 1`.
#' @param ... Additional arguments. Currently unused.
#' 
#' @return
#' An object of class `"crc_pred"`, i.e., a list with the following components:
#' 
#' - `population_size` -- the estimated population size,
#' - `outcome_total` -- the estimated outcome total (or `NULL`
#' when no outcome model was fitted),
#' - `by_groups` -- a `data.table` with one row per group, containing the
#' grouping variables and the grouped estimates (or `NULL` when `by = NULL`).
#' 
#' @examples
#' set.seed(123)
#' N <- 1000
#' population <- data.frame(
#'   source_1 = rbinom(N, 1, 0.5),
#'   source_2 = rbinom(N, 1, 0.4),
#'   source_3 = rbinom(N, 1, 0.3),
#'   group = sample(c("a", "b"), N, replace = TRUE)
#' )
#' population$outcome <- 1 + rpois(N, ifelse(population$group == "a", 1, 3))
#' 
#' # Keep only the captured units and right-censor outcomes as "5 or more"
#' sources <- c("source_1", "source_2", "source_3")
#' data <- population[rowSums(population[, sources]) > 0, ]
#' data$lower <- pmin(data$outcome, 5)
#' data$upper <- ifelse(data$outcome >= 5, Inf, data$outcome)
#' 
#' # Fit a capture-recapture model
#' fit <- crc_fit(
#'   data,
#'   captures = ~ source_1 + source_2 + source_3,
#'   capture_formula = ~ source_1 + source_2 + source_3 + group,
#'   outcome = c(lower = "lower", upper = "upper"),
#'   outcome_formula = ~ group
#' )
#' 
#' prediction <- predict(fit, by = ~ group)
#' prediction
#' summary(prediction)
#' 
#' # True values for comparison
#' c(population_size = N, outcome_total = sum(population$outcome))
#' tapply(population$outcome, population$group, sum)
#' 
#' @import data.table
#' 
#' @family fitting functions
#' @family prediction functions
#' 
#' @export
predict.crc_fit <- function(
  object,
  by = NULL,
  ...
) {

  if (!inherits(object, "crc_fit") || !isTRUE(object$fitted)) {
    stop("`object` must be a fitted `crc_fit` object.", call. = FALSE)
  }

  groups <- if (is.null(by)) {
    character()
  } else {
    if (!inherits(by, "formula") || length(by) != 2L) {
      stop("`by` must be `NULL` or a one-sided formula.", call. = FALSE)
    }

    by_terms <- terms(by)
    groups <- all.vars(by)

    if (!identical(attr(by_terms, "term.labels"), groups)) {
      stop(
        "`by` may contain only untransformed variable names joined by `+`.",
        call. = FALSE
      )
    }

    groups
  }

  if (!is.null(by) && !length(groups)) {
    stop("`by` must identify at least one grouping variable.", call. = FALSE)
  }

  allowed <- setdiff(object$capture_model$variables, object$captures$names)
  if (object$latent_classes > 1L) {
    allowed <- c(allowed, ".latent")
  }
  invalid <- setdiff(groups, allowed)
  if (length(invalid)) {
    stop(
      "Invalid grouping variables: ",
      paste0("`", invalid, "`", collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  matrices <- object$model_matrices
  observed <- copy(matrices$states$data[, groups, with = FALSE])
  observed[, "population_size" := object$em_fit$state_weights]

  outcome_fit <- object$em_fit$outcome_fit
  if (!is.null(outcome_fit)) {
    sigma <- outcome_fit$sigma
    log_tail <- function(q, mu, shifted = FALSE) {
      if (object$outcome_dist == "ztpois") {
        return(ppois(q, lambda = mu, lower.tail = FALSE, log.p = TRUE))
      }
      if (shifted) {
        return(nb_log_survival_crc(q, mu * (1 + sigma), sigma / (1 + sigma)))
      }
      nb_log_survival_crc(q, mu, sigma)
    }
    conditional_mean <- function(outcome, mu) {
      exact <- outcome$status == "exact"
      right <- outcome$status == "right_censored"
      interval <- outcome$status == "interval_censored"
      value <- exp(log(mu) - log_tail(0, mu))
      value[exact] <- outcome$lower[exact]
      value[right] <- exp(
        log(mu[right]) +
          log_tail(outcome$lower[right] - 2, mu[right], TRUE) -
          log_tail(outcome$lower[right] - 1, mu[right])
      )
      value[interval] <- exp(
        log(mu[interval]) +
          log_sub_crc(
            log_tail(outcome$lower[interval] - 2, mu[interval], TRUE),
            log_tail(outcome$upper[interval] - 1, mu[interval], TRUE)
          ) -
          log_sub_crc(
            log_tail(outcome$lower[interval] - 1, mu[interval]),
            log_tail(outcome$upper[interval], mu[interval])
          )
      )
      value
    }
    observed[,
      "outcome_total" := get("population_size") *
        conditional_mean(
          matrices$states$outcome,
          outcome_fit$fitted_mean
        )
    ]
  }

  unseen_cells <- matrices$capture$unobserved
  unseen <- copy(matrices$capture$cells[unseen_cells, groups, with = FALSE])
  unseen[,
    "population_size" := object$em_fit$capture_fit$fitted_mean[unseen_cells]
  ]
  if (!is.null(outcome_fit)) {
    x <- model.matrix(
      object$outcome_model$terms,
      matrices$capture$cells[unseen_cells]
    )
    mu <- exp(drop(x %*% outcome_fit$coefficients))
    if (anyNA(mu) || any(!is.finite(mu)) || any(mu <= 0)) {
      stop(
        "The outcome model produced invalid means for unobserved cells.",
        call. = FALSE
      )
    }
    unseen[,
      "outcome_total" := get("population_size") * exp(log(mu) - log_tail(0, mu))
    ]
  }

  result <- rbindlist(list(observed, unseen), use.names = TRUE)
  measures <- intersect(c("population_size", "outcome_total"), names(result))
  by_groups <- if (!is.null(by)) {
    result[, lapply(.SD, sum), by = groups, .SDcols = measures]
  } else NULL

  structure(
    list(
      population_size = sum(result[["population_size"]]),
      outcome_total = if (is.null(outcome_fit)) NULL else sum(result[["outcome_total"]]),
      by_groups = by_groups
    ),
    class = "crc_pred"
  )

}