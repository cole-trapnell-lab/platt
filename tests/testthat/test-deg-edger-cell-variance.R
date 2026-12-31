# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

# The likelihood of C summed cell by cell, relative to the first value of the grid.
direct_likelihood <- function(data, grid) {
  y <- as.matrix(data$counts)
  one <- function(gene, C) {
    total <- 0
    for (embryo in unique(data$metadata$embryo)) {
      cells <- data$metadata$embryo == embryo
      s <- data$metadata$total_umis[cells]
      mean <- s * sum(y[gene, cells]) / sum(s)
      if (sum(mean) == 0) next
      total <- total + sum(dnbinom(y[gene, cells], mu = mean, size = 1 / C, log = TRUE)) -
        0.5 * log(sum(mean / (1 + C * mean)))
    }
    total
  }
  # Terms without C are left out of the module's version, so only differences can be compared.
  result <- outer(seq_len(nrow(y)), grid, Vectorize(one))
  result - result[, 1]
}
module_likelihood <- function(data) {
  result <- edger_cell_log_likelihood(edger_prepare_inputs(data$counts, data$metadata), EDGER_CONSTANTS)
  result - result[, 1]
}
grid <- EDGER_CONSTANTS$cell_dispersion_grid
four_embryos <- simulated_embryos()[c(1, 2, 7, 8), ]

test_that("the likelihood equals a cell-by-cell calculation", {
  data <- simulate_cells(n_genes = 6, cells_per_embryo = 12, embryos = four_embryos)
  expect_equal(module_likelihood(data), direct_likelihood(data, grid), tolerance = 1e-8)
})

test_that("with more than 20 cells per embryo, grouping by depth changes little", {
  data <- simulate_cells(n_genes = 40, cells_per_embryo = 100, embryos = four_embryos)
  # Exact if the cells of a group are equally deep ...
  equal_depth <- data
  equal_depth$metadata$total_umis <- rep(rep(20000 + 3000 * 1:20, each = 5), 4)
  expect_equal(module_likelihood(equal_depth), direct_likelihood(equal_depth, grid), tolerance = 1e-8)
  # ... and otherwise close, in units of the log likelihood, for the values of C that matter: those
  # within 8 of the maximum. Far from it the difference can be several units.
  exact <- direct_likelihood(data, grid)
  exact <- exact - apply(exact, 1, max)
  grouped <- module_likelihood(data)
  grouped <- grouped - apply(grouped, 1, max)
  expect_lt(max(abs(grouped - exact)[exact > -8]), 0.1)
})

test_that("cells are grouped by depth without losing any", {
  depth <- c(runif(55, 100, 5000), runif(7, 100, 5000))
  groups <- edger_group_cells_by_depth(depth, rep(1:2, c(55, 7)), 20)
  expect_equal(as.numeric(table(groups$embryo)), c(20, 7))
  expect_equal(as.numeric(tapply(groups$n_cells, groups$embryo, sum)), c(55, 7))
  expect_equal(sum(groups$n_cells * groups$mean_total_umis), sum(depth))
})

test_that("a known cell dispersion is recovered", {
  data <- simulate_cells(n_genes = 300, cells_per_embryo = 40, cell_dispersion = 3)
  fit <- fit_edger(data$counts, data$metadata)
  expect_equal(median(fit$cell_variance$estimate), 3, tolerance = 0.1)
})
