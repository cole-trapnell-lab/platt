# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

embryos <- edger_summarize_embryos(simulate_cells(n_genes = 2)$metadata)
shared <- embryos$in_shared_collection

test_that("the adjusted profile likelihood agrees with edgeR where edgeR converges", {
  set.seed(8)
  counts <- matrix(rnbinom(4 * sum(shared), mu = 80, size = 10), 4)
  cell_dispersion <- c(0.5, 1, 2, 4)
  cell_part <- outer(cell_dispersion, embryos$inverse_effective_cells[shared])
  result <- edger_adjusted_profile_log_likelihood(counts, embryos[shared, ], cell_dispersion, EDGER_CONSTANTS)
  design <- edger_design_matrix(embryos[shared, ], TRUE)
  offset <- matrix(log(embryos$total_umis[shared]), 4, sum(shared), byrow = TRUE)
  from_edger <- vapply(EDGER_CONSTANTS$embryo_dispersion_computed, function(b) {
    as.numeric(edgeR::adjustedProfileLik(b + cell_part, counts, design, offset))
  }, numeric(4))
  expect_equal(result - result[, 1], from_edger - from_edger[, 1], tolerance = 1e-5)
})

test_that("with one group only, the design has no effect and still agrees with edgeR", {
  set.seed(10)
  controls <- embryos[!embryos$is_knockout, ]
  counts <- matrix(rnbinom(4 * nrow(controls), mu = 80, size = 10), 4)
  cell_dispersion <- c(0.5, 1, 2, 4)
  result <- edger_adjusted_profile_log_likelihood(counts, controls, cell_dispersion, EDGER_CONSTANTS)
  design <- model.matrix(~ 0 + factor(controls$collection))
  offset <- matrix(log(controls$total_umis), 4, nrow(controls), byrow = TRUE)
  cell_part <- outer(cell_dispersion, controls$inverse_effective_cells)
  from_edger <- vapply(EDGER_CONSTANTS$embryo_dispersion_computed, function(b) {
    as.numeric(edgeR::adjustedProfileLik(b + cell_part, counts, design, offset))
  }, numeric(4))
  expect_equal(result - result[, 1], from_edger - from_edger[, 1], tolerance = 1e-5)
})

# A small embryo table: collections, groups, equal depth, and f = 0.05.
small_table <- function(collection, is_knockout) {
  data.frame(collection = collection, is_knockout = is_knockout, total_umis = 1000, inverse_effective_cells = 0.05)
}

test_that("embryos of a collection or group without UMIs add nothing", {
  twelve <- small_table(rep(c("a", "b"), each = 6), rep(c(TRUE, FALSE), 6))
  only_in_b <- matrix(c(rep(0, 6), 4, 7, 2, 9, 3, 5), 1)
  in_b <- twelve$collection == "b"
  expect_equal(edger_embryo_likelihood(only_in_b, twelve, 2, EDGER_CONSTANTS),
               edger_embryo_likelihood(only_in_b[, in_b, drop = FALSE], twelve[in_b, ], 2, EDGER_CONSTANTS))
  only_in_controls <- matrix(rep(c(0, 6), 6) * c(1, 1, 1, 2, 1, 1), 1)
  control <- !twelve$is_knockout
  expect_equal(edger_embryo_likelihood(only_in_controls, twelve, 2, EDGER_CONSTANTS),
               edger_embryo_likelihood(only_in_controls[, control, drop = FALSE], twelve[control, ], 2,
                                       EDGER_CONSTANTS))
})

test_that("without a residual degree of freedom the likelihood is flat or absent", {
  two <- small_table("a", c(TRUE, FALSE))
  expect_null(edger_embryo_likelihood(matrix(3, 1, 2), two, 2, EDGER_CONSTANTS))
  four <- small_table(c("a", "a", "b", "b"), FALSE)
  without_umis <- edger_embryo_likelihood(matrix(0, 1, 4), four, 2, EDGER_CONSTANTS)
  expect_true(all(without_umis == 1))
})

test_that("the spline passes through the computed values", {
  from <- log(EDGER_CONSTANTS$embryo_dispersion_computed)
  expect_equal(edger_spline_weights(from, from), diag(length(from)))
})

test_that("each other collection has a likelihood of its own", {
  data <- simulate_cells(n_genes = 30)
  inputs <- edger_prepare_inputs(data$counts, data$metadata)
  likelihoods <- edger_embryo_likelihoods(inputs, rep(2, 30), EDGER_CONSTANTS)
  expect_named(likelihoods, c("shared_collections", "c"))
})
