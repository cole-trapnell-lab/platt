# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

embryos <- edger_summarize_embryos(simulate_cells(n_genes = 2)$metadata)
embryos <- embryos[embryos$in_shared_collection, ]

test_that("the standard error follows the formula", {
  counts <- matrix(rep(c(2, 20), each = nrow(embryos)), 2, byrow = TRUE)
  one_group <- modifyList(EDGER_CONSTANTS, list(filter_expression_groups = 1))
  result <- edger_filter_standard_error(counts, embryos, c(0.1, 0.3), c(1, 3), one_group)
  S <- embryos$total_umis
  f <- embryos$inverse_effective_cells
  k <- embryos$is_knockout
  share <- sum(S[k]) / sum(S)
  total <- rowSums(counts)
  expected <- 1 / (total * share) + 1 / (total * (1 - share)) +
    0.2 * (sum(S[k]^2) / sum(S[k])^2 + sum(S[!k]^2) / sum(S[!k])^2) +
    2 * (sum(f[k] * S[k]^2) / sum(S[k])^2 + sum(f[!k] * S[!k]^2) / sum(S[!k])^2)
  expect_equal(result^2, expected)
})

test_that("medians are taken in ten equal groups, and genes with the same total stay together", {
  set.seed(14)
  n_genes <- 230
  counts <- matrix(rpois(n_genes * nrow(embryos), rep(exp(rnorm(n_genes, 0, 1.2)), nrow(embryos))), n_genes) + 1
  B <- rexp(n_genes, 10)
  C <- rexp(n_genes, 1)
  total <- rowSums(counts)
  expect_gt(sum(duplicated(total)), 50)
  # Group of a gene: the tenth of all genes in which the middle of its tie lies.
  position <- vapply(total, function(x) (sum(total < x) + sum(total == x) / 2) / n_genes, numeric(1))
  group <- pmin(floor(10 * position), 9)
  expect_length(unique(group), 10)
  median_b <- vapply(group, function(own) median(B[group == own]), numeric(1))
  median_c <- vapply(group, function(own) median(C[group == own]), numeric(1))
  S <- embryos$total_umis
  k <- embryos$is_knockout
  over_groups <- function(x) sum(x[k]) / sum(S[k])^2 + sum(x[!k]) / sum(S[!k])^2
  expected <- (1 / sum(S[k]) + 1 / sum(S[!k])) * sum(S) / total + median_b * over_groups(S^2) +
    median_c * over_groups(embryos$inverse_effective_cells * S^2)
  expect_equal(edger_filter_standard_error(counts, embryos, B, C, EDGER_CONSTANTS)^2, expected)
})

test_that("only the total matters, not how the UMIs divide between the groups", {
  even <- matrix(4, 1, nrow(embryos))
  uneven <- matrix(ifelse(embryos$is_knockout, 8, 0), 1)
  expect_equal(edger_filter_standard_error(even, embryos, 0.1, 1, EDGER_CONSTANTS),
               edger_filter_standard_error(uneven, embryos, 0.1, 1, EDGER_CONSTANTS))
})

test_that("genes without UMIs are never eligible, and the limit is exactly fourfold", {
  expect_equal(edger_filter_standard_error(matrix(0, 1, nrow(embryos)), embryos, 0.1, 1, EDGER_CONSTANTS), Inf)
  limit <- log(4) / 3.29
  result <- edger_filter_genes(c(limit * 0.999, limit * 1.001, Inf), EDGER_CONSTANTS)
  expect_equal(result$eligible, c(TRUE, FALSE, FALSE))
  expect_equal(result$smallest_detectable_fold_change[1:2], 4^c(0.999, 1.001))
})
