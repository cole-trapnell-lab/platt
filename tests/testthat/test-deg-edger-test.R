# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

embryos <- edger_summarize_embryos(simulate_cells(n_genes = 2)$metadata)
embryos <- embryos[embryos$in_shared_collection, ]

test_that("the variance of the effect equals that of a weighted regression", {
  mean <- matrix(rep(c(5, 40), each = nrow(embryos)), 2, byrow = TRUE)
  result <- edger_log_effect_variance(mean, embryos, 0.1, c(1, 2))
  design <- edger_design_matrix(embryos, TRUE)
  for (gene in 1:2) {
    weight <- 1 / (1 / mean[gene, ] + 0.1 + gene * embryos$inverse_effective_cells)
    covariance <- solve(t(design) %*% (weight * design))
    expect_equal(exp(result[gene]), covariance["knockout", "knockout"])
  }
})

test_that("known dispersions give the largest degrees of freedom and return the dispersion", {
  grid <- EDGER_CONSTANTS$embryo_dispersion_grid
  posterior <- matrix(0, 1, length(grid))
  posterior[1, 12] <- 1
  result <- edger_effect_variance_uncertainty(matrix(30, 1, nrow(embryos)), embryos, posterior, 1, NULL,
                                              EDGER_CONSTANTS)
  expect_equal(result$degrees_of_freedom, 1e4)
  expect_equal(result$embryo_dispersion, grid[12], tolerance = 1e-3)
  expect_equal(result$log_variance_uncertainty, 0)
})

test_that("uncertain dispersions give fewer degrees of freedom, by the trigamma rule", {
  grid <- EDGER_CONSTANTS$embryo_dispersion_grid
  posterior <- matrix(1 / length(grid), 1, length(grid))
  result <- edger_effect_variance_uncertainty(matrix(300, 1, nrow(embryos)), embryos, posterior, 1, NULL,
                                              EDGER_CONSTANTS)
  expect_lt(result$degrees_of_freedom, 5)
  expect_equal(trigamma(result$degrees_of_freedom / 2), result$log_variance_uncertainty, tolerance = 1e-6)
})

test_that("the cell posterior adds its share, and few degrees of freedom are handled", {
  constants <- EDGER_CONSTANTS
  expected <- matrix(50, 2, nrow(embryos))
  wide_b <- matrix(1 / 31, 2, 31)
  wide_c <- matrix(1 / 21, 2, 21)
  result <- edger_effect_variance_uncertainty(expected, embryos, wide_b, c(1, 3), wide_c, constants)
  by_hand <- vapply(1:2, function(gene) {
    log_v <- function(b, c) edger_log_effect_variance(expected[gene, , drop = FALSE], embryos, b, c)
    over_b <- vapply(constants$embryo_dispersion_grid, log_v, numeric(1), c = c(1, 3)[gene])
    typical_b <- exp(mean(log(constants$embryo_dispersion_grid)))
    over_c <- vapply(constants$cell_dispersion_grid, function(c) log_v(typical_b, c), numeric(1))
    mean((over_b - mean(over_b))^2) + mean((over_c - mean(over_c))^2)
  }, numeric(1))
  expect_equal(result$log_variance_uncertainty, by_hand)
  expect_lt(max(result$degrees_of_freedom), 3)
  expect_equal(trigamma(result$degrees_of_freedom / 2), by_hand, tolerance = 1e-6)
  # The variance at the B that is used equals M - log(nu/2) + digamma(nu/2), unless the grid ends.
  nu <- result$degrees_of_freedom
  target <- result$mean_log_variance - log(nu / 2) + digamma(nu / 2)
  used <- edger_log_effect_variance(expected, embryos, result$embryo_dispersion, c(1, 3))
  inside <- result$embryo_dispersion > 0.0011
  expect_equal(used[inside], target[inside], tolerance = 0.01)
})

test_that("the test gives the likelihood ratio, degrees of freedom and p-value by hand", {
  set.seed(12)
  counts <- rbind(rnbinom(nrow(embryos), mu = 30, size = 5), ifelse(embryos$is_knockout, 0, 12))
  grid <- EDGER_CONSTANTS$embryo_dispersion_grid
  posterior <- matrix(dnorm(log(grid), log(0.1), 0.5), 2, 31, byrow = TRUE)
  posterior <- posterior / rowSums(posterior)
  result <- edger_test_knockout_effect(counts, embryos, posterior, c(1, 1), NULL, EDGER_CONSTANTS)
  phi <- result$embryo_dispersion[1] + embryos$inverse_effective_cells
  log_likelihood <- function(p) {
    mean <- embryos$total_umis * exp(p[match(embryos$collection, c("a", "b"))] + p[3] * embryos$is_knockout)
    sum(dnbinom(counts[1, ], mu = mean, size = 1 / phi, log = TRUE))
  }
  start <- rep(log(sum(counts[1, ]) / sum(embryos$total_umis)), 2)
  maximize <- function(f, start) optim(start, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-15))
  with_effect <- maximize(log_likelihood, c(start, 0))
  without_effect <- maximize(function(p) log_likelihood(c(p, 0)), start)
  expect_equal(result$test_statistic[1], 2 * (with_effect$value - without_effect$value), tolerance = 1e-6)
  expect_equal(result$log2_fold_change[1], with_effect$par[3] / log(2), tolerance = 1e-4)
  expect_equal(result$p_value, pf(result$test_statistic, 1, result$degrees_of_freedom, lower.tail = FALSE))
  # Absent in the knockouts: a very large negative fold change, and a finite statistic.
  expect_true(all(result$converged))
  expect_lt(result$log2_fold_change[2], -10)
  expect_gt(result$test_statistic[2], 10)
})

test_that("the standard error is on the log2 scale, for a known dispersion and no change", {
  set.seed(13)
  counts <- matrix(rnbinom(2 * nrow(embryos), mu = 40, size = 5), 2)
  grid <- EDGER_CONSTANTS$embryo_dispersion_grid
  known_b <- matrix(1 * (seq_along(grid) == 15), 2, length(grid), byrow = TRUE)
  result <- edger_test_knockout_effect(counts, embryos, known_b, c(0.5, 2), NULL, EDGER_CONSTANTS)
  design <- edger_design_matrix(embryos, TRUE)
  for (gene in 1:2) {
    mean <- embryos$total_umis * sum(counts[gene, ]) / sum(embryos$total_umis)
    weight <- 1 / (1 / mean + grid[15] + c(0.5, 2)[gene] * embryos$inverse_effective_cells)
    natural_log <- sqrt(solve(t(design) %*% (weight * design))["knockout", "knockout"])
    expect_equal(result$standard_error[gene], natural_log / log(2))
  }
})

test_that("interpolation returns the position of the target and stays within the grid", {
  values <- matrix(c(1, 2, 4), 3, 3, byrow = TRUE)
  expect_equal(edger_interpolate_grid(values, c(3, 0, 9), c(10, 20, 30), 1e-12), c(25, 10, 30))
})
