library(misclassCRC)

data <- data.frame(
  source_1 = rep(c(1L, 0L, 0L, 1L, 1L, 0L), 4L),
  source_2 = rep(c(0L, 1L, 0L, 1L, 0L, 1L), 4L),
  source_3 = rep(c(0L, 0L, 1L, 0L, 1L, 1L), 4L),
  group = factor(rep(c("a", "b"), 12L)),
  outcome = rep(c(1, 2, 3, 10, 2, 14), 4L)
)

fit_case <- function(
  capture_formula = ~ source_1 + source_2 + source_3 + group,
  ...
) {
  crc_fit(
    data,
    captures = ~ source_1 + source_2 + source_3,
    capture_formula = capture_formula,
    ...
  )
}

# Collect messages without printing them; warnings are muffled.
collect_messages <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(
    expr,
    message = function(m) {
      messages <<- c(messages, sub("\n$", "", conditionMessage(m)))
      invokeRestart("muffleMessage")
    },
    warning = function(w) invokeRestart("muffleWarning")
  )
  list(value = value, messages = messages)
}

iteration_numbers <- function(lines) {
  as.integer(sub("^Iteration +([0-9]+).*$", "\\1", lines))
}

# Converged fit: header, first, every tenth, and last iteration, and footer.
converged <- collect_messages(fit_case(
  outcome = "outcome", outcome_formula = ~ group,
  outcome_dist = "ztpois", verbose = TRUE
))
iterations <- converged$value$em_fit$iterations
all_iterations <- seq_len(iterations)
reported <- all_iterations[
  all_iterations == 1L | all_iterations %% 10L == 0L |
    all_iterations == iterations
]
n_messages <- length(converged$messages)
iteration_lines <- converged$messages[-c(1L, n_messages)]

expect_true(converged$value$em_fit$converged)
expect_equal(
  converged$messages[1L],
  "EM algorithm: 24 observed units, 1 latent class"
)
expect_equal(n_messages, length(reported) + 2L)
expect_equal(iteration_numbers(iteration_lines), reported)
expect_equal(iteration_lines[1L], "Iteration    1")
expect_true(all(grepl(
  "^Iteration +[0-9]+: max change [0-9]\\.[0-9]e[-+][0-9]{2}$",
  iteration_lines[-1L]
)))
expect_equal(
  converged$messages[n_messages],
  paste0("EM algorithm converged after ", iterations, " iterations.")
)

# Non-converged fit: no footer, padding follows `max_iter`, warning kept.
limited <- collect_messages(fit_case(
  control = list(em = list(max_iter = 20L)), verbose = TRUE
))

expect_false(limited$value$em_fit$converged)
expect_equal(
  limited$messages,
  c(
    "EM algorithm: 24 observed units, 1 latent class",
    "Iteration  1",
    grep("^Iteration 10: max change ", limited$messages, value = TRUE),
    grep("^Iteration 20: max change ", limited$messages, value = TRUE)
  )
)
expect_equal(length(limited$messages), 4L)
expect_warning(
  suppressMessages(fit_case(
    control = list(em = list(max_iter = 20L)), verbose = TRUE
  )),
  pattern = "did not converge after 20 iterations"
)

# Header with several latent classes.
set.seed(42)
latent <- collect_messages(fit_case(
  capture_formula = ~ source_1 + source_2 + source_3 + group + .latent,
  latent_classes = 2L, verbose = TRUE
))
expect_equal(
  latent$messages[1L],
  "EM algorithm: 24 observed units, 2 latent classes"
)

# No messages when `verbose = FALSE`.
expect_silent(fit_case())
