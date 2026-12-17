#' Perform One EM Iteration
#' 
#' @noRd
em_iteration_crc <- function(
  model_matrices,
  cell_counts,
  state_weights,
  outcome_dist,
  control,
  capture_start,
  outcome_start
) {

  capture_fit <- maximize_capture_crc(
    model_matrices = model_matrices,
    cell_counts = cell_counts,
    start = capture_start,
    glm_control = list(
      maxit = control$capture$max_iter,
      epsilon = control$capture$tolerance
    )
  )

  outcome_fit <- NULL
  outcome_loglik <- NULL

  if (!is.null(model_matrices$outcome_matrix)) {
    outcome_fit <- maximize_outcome_crc(
      model_matrices = model_matrices,
      state_weights = state_weights,
      outcome_dist = outcome_dist,
      start = outcome_start,
      optim_control = list(
        maxit = control$outcome$max_iter,
        reltol = control$outcome$relative_tolerance
      )
    )

    outcome_loglik <- outcome_loglik_crc(
      outcome = model_matrices$states$outcome,
      mu = outcome_fit$fitted_mean,
      outcome_dist = outcome_dist,
      sigma = outcome_fit$sigma
    )
  }

  expectation <- expectation_crc(
    model_matrices = model_matrices,
    capture_mean = capture_fit$fitted_mean,
    outcome_loglik = outcome_loglik
  )

  structure(
    list(
      capture_fit = capture_fit,
      outcome_fit = outcome_fit,
      state_weights = expectation$state_weights,
      cell_counts = expectation$cell_counts
    ),
    class = "crc_em_iteration"
  )

}

#' Perform the EM Algorithm
#' 
#' @noRd
perform_em_crc <- function(
  model_matrices,
  initialization,
  outcome_dist,
  control,
  verbose
) {

  state_weights <- initialization$state_weights
  cell_counts <- initialization$cell_counts
  previous <- NULL
  converged <- FALSE
  stable_iterations <- 0L

  if (verbose) {
    n_units <- length(unique(model_matrices$states$observation_id))
    n_classes <- nlevels(model_matrices$states$data[[".latent"]])
    width <- nchar(format(control$em$max_iter, scientific = FALSE))
    message(
      "EM algorithm: ",
      format(n_units, big.mark = ","), " observed units, ",
      n_classes, if (n_classes == 1L) " latent class" else " latent classes"
    )
  }

  for (iter in seq_len(control$em$max_iter)) {
    capture_start <- if (is.null(previous)) {
      NULL
    } else {
      previous$capture_fit$coefficients
    }

    outcome_start <- NULL
    if (!is.null(previous$outcome_fit)) {
      outcome_start <- previous$outcome_fit$coefficients
      if (outcome_dist == "ztnegbin") {
        outcome_start <- c(
          outcome_start,
          log_sigma = log(previous$outcome_fit$sigma)
        )
      }
    }

    current <- em_iteration_crc(
      model_matrices = model_matrices,
      cell_counts = cell_counts,
      state_weights = state_weights,
      outcome_dist = outcome_dist,
      control = control,
      capture_start = capture_start,
      outcome_start = outcome_start
    )

    changes <- c(
      state_weights = Inf,
      cell_counts = Inf
    )

    if (!is.null(previous)) {
      changes["state_weights"] <- max(abs(
        current$state_weights - previous$state_weights
      ))

      scale <- pmax(1, previous$cell_counts)
      changes["cell_counts"] <- max(
        abs(
          current$cell_counts - previous$cell_counts
        ) /
          scale
      )
    }

    maximum <- max(changes)
    if (is.finite(maximum) && maximum < control$em$tolerance) {
      stable_iterations <- stable_iterations + 1L
    } else {
      stable_iterations <- 0L
    }

    converged <- stable_iterations >= 3L

    if (verbose) {
      last <- converged || iter == control$em$max_iter
      if (iter == 1L || iter %% 10L == 0L || last) {
        change <- if (is.finite(maximum)) {
          paste0(": max change ", formatC(maximum, format = "e", digits = 1))
        } else {
          ""
        }
        message("Iteration ", formatC(iter, width = width), change)
      }
    }

    previous <- current
    state_weights <- current$state_weights
    cell_counts <- current$cell_counts

    if (converged) {
      break
    }
  }

  if (verbose && converged) {
    message(
      "EM algorithm converged after ",
      format(iter, big.mark = ","), " iterations."
    )
  }

  current$iterations <- iter
  current$converged <- converged
  current$convergence <- list(
    maximum = maximum,
    changes = changes
  )
  class(current) <- "crc_em_fit"
  current

}