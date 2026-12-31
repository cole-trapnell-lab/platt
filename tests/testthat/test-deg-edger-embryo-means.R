# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

total_umis <- c(900, 1200, 1500, 800, 1000, 2000, 700, 1100)
collection <- rep(c("a", "b"), each = 4)
is_knockout <- rep(c(TRUE, TRUE, FALSE, FALSE), 2)

test_that("the fit reaches the maximum found by a general optimizer", {
  set.seed(3)
  counts <- matrix(rnbinom(5 * 8, mu = 12, size = 3), 5)
  dispersion <- matrix(runif(40, 0.05, 0.6), 5)
  fit <- edger_fit_embryo_means(counts, total_umis, collection, is_knockout, dispersion, TRUE, EDGER_CONSTANTS)
  expect_true(all(fit$converged))
  for (gene in 1:5) {
    minus_log_likelihood <- function(p) {
      mean <- total_umis * exp(p[match(collection, c("a", "b"))] + p[3] * is_knockout)
      -sum(dnbinom(counts[gene, ], mu = mean, size = 1 / dispersion[gene, ], log = TRUE))
    }
    start <- c(unname(fit$collection_level[gene, ]) + 0.1, 0)
    best <- optim(start, minus_log_likelihood, method = "BFGS", control = list(reltol = 1e-14))
    expect_equal(fit$effect[gene], best$par[3], tolerance = 1e-4)
    expect_equal(minus_log_likelihood(c(fit$collection_level[gene, ], fit$effect[gene])), best$value, tolerance = 1e-9)
  }
})

test_that("genes absent in a collection or a group are handled", {
  counts <- rbind(c(0, 0, 0, 0, 5, 9, 2, 4), c(0, 0, 6, 3, 0, 0, 2, 7))
  dispersion <- matrix(0.2, 2, 8)
  fit <- edger_fit_embryo_means(counts, total_umis, collection, is_knockout, dispersion, TRUE, EDGER_CONSTANTS)
  expect_true(all(is.finite(fit$log_likelihood)))
  in_b <- collection == "b"
  only_b <- edger_fit_embryo_means(counts[1, in_b, drop = FALSE], total_umis[in_b], collection[in_b], is_knockout[in_b],
                                   dispersion[1, in_b, drop = FALSE], TRUE, EDGER_CONSTANTS)
  expect_equal(fit$effect[1], only_b$effect)
  expect_equal(fit$log_likelihood[1], only_b$log_likelihood)
  expect_lt(fit$effect[2], -5)
})

test_that("a gene absent in one group converges at any depth, with the right likelihood", {
  dispersion <- matrix(0.2, 1, 8)
  for (present_group in c(TRUE, FALSE)) {
    present <- is_knockout == present_group
    for (gene_umis in c(1e2, 1e4, 1e6, 1e8)) {
      counts <- matrix(0, 1, 8)
      counts[1, present] <- round(gene_umis * total_umis[present] / sum(total_umis[present]))
      fit <- edger_fit_embryo_means(counts, total_umis, collection, is_knockout, dispersion, TRUE, EDGER_CONSTANTS)
      expect_true(fit$converged)
      expect_lte(abs(fit$effect), 30)
      # At the maximum the absent group adds nothing, so only the other group's embryos count.
      other_group <- edger_fit_embryo_means(counts[, present, drop = FALSE], total_umis[present], collection[present],
                                            is_knockout[present], dispersion[, present, drop = FALSE], FALSE,
                                            EDGER_CONSTANTS)
      expect_equal(fit$log_likelihood, other_group$log_likelihood, tolerance = 1e-10)
      # Parameters and likelihood belong together.
      mean <- exp(log(total_umis) + fit$collection_level[1, match(collection, c("a", "b"))] + fit$effect * is_knockout)
      by_hand <- sum(counts * log(mean) - (counts + 5) * log1p(0.2 * mean))
      expect_equal(fit$log_likelihood, by_hand, tolerance = 1e-10)
    }
  }
})

test_that("the information about the effect equals the Schur complement", {
  knockout <- matrix(c(2, 0, 5, 1), 2)
  control <- matrix(c(3, 4, 0, 6), 2)
  total <- knockout + control
  expect_equal(edger_effect_information(knockout, control), rowSums(knockout) - rowSums(knockout^2 / total))
  expect_equal(edger_effect_information(matrix(0, 1, 2), matrix(0, 1, 2)), 0)
})

test_that("a finished gene is at its maximum: no step is predicted to raise the likelihood", {
  set.seed(9)
  n_genes <- 400
  counts <- matrix(rnbinom(n_genes * 8, mu = rep(c(0.2, 2, 50, 5000), each = 100), size = 1), n_genes)
  counts <- counts[rowSums(counts) > 0, ]
  dispersion <- matrix(exp(runif(length(counts), log(0.001), log(10))), nrow(counts))
  for (with_effect in c(TRUE, FALSE)) {
    fit <- edger_fit_embryo_means(counts, total_umis, collection, is_knockout, dispersion, with_effect, EDGER_CONSTANTS)
    expect_true(all(fit$converged))
    # Slope of the log likelihood in each direction, and what a Newton step could still gain.
    log_mean <- matrix(log(total_umis), nrow(counts), 8, byrow = TRUE) +
      fit$collection_level[, match(collection, c("a", "b"))] + outer(fit$effect, is_knockout)
    mean <- exp(log_mean)
    used <- cbind(rowSums(counts[, 1:4]) > 0, rowSums(counts[, 5:8]) > 0)[, rep(1:2, each = 4)]
    score <- used * (counts - mean) / (1 + dispersion * mean)
    information <- used * mean * (1 + dispersion * counts) / (1 + dispersion * mean)^2
    in_a <- collection == "a"
    for (direction in list(in_a, !in_a, if (with_effect) is_knockout)) {
      if (is.null(direction)) next
      slope <- rowSums(score[, direction])
      possible_gain <- slope^2 / pmax(rowSums(information[, direction]), 1e-10)
      expect_lt(max(possible_gain[abs(fit$effect) < 30]), 1e-8)
    }
  }
})
