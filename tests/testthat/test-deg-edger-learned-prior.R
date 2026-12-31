# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

log_grid <- log(EDGER_CONSTANTS$embryo_dispersion_grid)

test_that("grid probabilities sum to one and their derivatives are right", {
  at <- function(mean, sd) edger_normal_on_grid(mean, sd, log_grid)$probability
  result <- edger_normal_on_grid(c(-4, -1), 0.7, log_grid)
  expect_equal(rowSums(result$probability), c(1, 1))
  h <- 1e-5
  expect_equal(result$by_mean, (at(c(-4, -1) + h, 0.7) - at(c(-4, -1) - h, 0.7)) / (2 * h), tolerance = 1e-6)
  by_log_sd <- (at(c(-4, -1), 0.7 * exp(h)) - at(c(-4, -1), 0.7 * exp(-h))) / (2 * h)
  expect_equal(result$by_log_sd, by_log_sd, tolerance = 1e-6)
})

simulated_likelihoods <- function(n_genes, n_sets) {
  set.seed(5)
  z <- rnorm(n_genes)
  level <- rnorm(n_genes, -2 - 0.5 * z, 0.6)
  likelihoods <- lapply(seq_len(n_sets), function(h) {
    observed <- level + (h > 1) * 0.8 + rnorm(n_genes, 0, 0.3) + rnorm(n_genes, 0, 0.4)
    edger_scale_likelihood(-outer(observed, log_grid, `-`)^2 / (2 * 0.4^2))
  })
  names(likelihoods) <- paste0("set_", seq_len(n_sets))
  expression <- list(z = z, center = 0, scale = 1, learn_from = rep(TRUE, n_genes), gene_id = seq_len(n_genes))
  list(likelihoods = likelihoods, expression = expression)
}

test_that("the gradient of the objective agrees with finite differences", {
  for (n_sets in c(1, 3)) {
    data <- simulated_likelihoods(60, n_sets)
    parameters <- edger_prior_parameter_table(log(0.02), max(log_grid), n_sets - 1, EDGER_CONSTANTS)
    objective <- edger_prior_objective(data$likelihoods, data$expression$z, log_grid, parameters)
    point <- parameters$penalty_center + 0.1
    numeric_gradient <- vapply(seq_along(point), function(k) {
      step <- replace(numeric(length(point)), k, 1e-5)
      (objective$value(point + step) - objective$value(point - step)) / 2e-5
    }, numeric(1))
    expect_equal(objective$gradient(point), numeric_gradient, tolerance = 1e-6)
  }
})

test_that("known curve, spreads and shift are recovered", {
  data <- simulated_likelihoods(1500, 2)
  learned <- edger_learn_dispersion(data$likelihoods, exp(log_grid), data$expression, 0.02, EDGER_CONSTANTS)
  expect_equal(learned$prior$curve[["m0"]], -2, tolerance = 0.05)
  expect_equal(learned$prior$curve[["m1"]], -0.5, tolerance = 0.15)
  expect_equal(learned$prior$spread_between_genes, 0.6, tolerance = 0.1)
  expect_equal(learned$prior$spread_between_collections, 0.3, tolerance = 0.2)
  expect_equal(learned$prior$collection_shifts[["set_2"]], 0.8, tolerance = 0.1)
  expect_lt(learned$search$largest_gradient, 0.01)
  expect_equal(rowSums(learned$posterior), rep(1, 1500))
})

test_that("a gene without evidence gets the learned curve", {
  data <- simulated_likelihoods(300, 1)
  data$likelihoods[[1]][1, ] <- 1
  learned <- edger_learn_dispersion(data$likelihoods, exp(log_grid), data$expression, 0.02, EDGER_CONSTANTS)
  estimate <- edger_summarize_dispersion(as.character(1:300), learned, exp(log_grid))
  expect_equal(log(estimate$estimate[1]), log(estimate$curve[1]), tolerance = 0.02)
})

test_that("expression is standardized over the genes to learn from", {
  total <- c(1, 10, 100, 1000, 1e9)
  expression <- edger_standardize_expression(total, c(TRUE, TRUE, TRUE, TRUE, FALSE), EDGER_CONSTANTS)
  expect_equal(expression$z[1:4], as.numeric(scale(log(total[1:4] + 0.5))))
  expect_equal(expression$z[5], 2.5)
  expect_equal(edger_standardize_expression(c(3, 3), c(TRUE, TRUE), EDGER_CONSTANTS)$z, c(0, 0))
})

test_that("at most the wanted number of genes is used, spread over expression", {
  set.seed(6)
  expression <- list(z = round(rnorm(5000), 1), learn_from = rep(c(TRUE, FALSE), 2500),
                     gene_id = sprintf("g%04d", 1:5000))
  genes <- edger_choose_learning_genes(expression, 1500)
  expect_length(unique(genes), 1500)
  expect_true(all(expression$learn_from[genes]))
  expect_equal(range(expression$z[genes]), range(expression$z[expression$learn_from]))
  # Many genes are tied here; the order of the rows must not matter.
  order <- sample(5000)
  shuffled <- lapply(expression, function(values) values[order])
  expect_equal(shuffled$gene_id[edger_choose_learning_genes(shuffled, 1500)], expression$gene_id[genes])
})

test_that("a search that ends with every parameter at a limit has a finite gradient", {
  data <- simulated_likelihoods(30, 1)
  parameters <- edger_prior_parameter_table(log(0.02), max(log_grid), 0, EDGER_CONSTANTS)
  parameters$lower <- parameters$upper <- parameters$penalty_center
  search <- edger_search_prior(data$likelihoods, data$expression$z, log_grid, parameters,
                               list(parameters$penalty_center), EDGER_CONSTANTS)
  expect_equal(search$largest_gradient, 0)
  expect_equal(search$at_limit, parameters$name)
})

test_that("the polish is kept only if it helps", {
  before <- list(objective = 5, par = 1)
  expect_equal(edger_better_search(before, list(objective = 4, par = 2))$par, 2)
  for (failed in c(6, NaN, Inf)) {
    expect_equal(edger_better_search(before, list(objective = failed, par = 2))$par, 1)
  }
})

test_that("a search that stops too early gives a warning", {
  data <- simulated_likelihoods(30, 1)
  parameters <- edger_prior_parameter_table(log(0.02), max(log_grid), 0, EDGER_CONSTANTS)
  search <- function(...) {
    constants <- modifyList(EDGER_CONSTANTS, list(...))
    edger_search_prior(data$likelihoods, data$expression$z, log_grid, parameters,
                       list(parameters$penalty_center + 1), constants)
  }
  expect_warning(search(prior_search_max_iterations = 1), "stopped before the maximum")
  expect_silent(search())
})
