# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

test_that("the interval of a parabola is right, also with coarse and shifted grids", {
  for (by in c(0.05, 0.4, 1.7)) {
    heights <- seq(-6, 6, by = by)
    result <- edger_evidence_interval(heights, -(heights - 0.3)^2 / 2)
    expect_equal(unname(result), 0.3 + c(0, -1, 1) * sqrt(qchisq(0.95, 1)), tolerance = 0.01)
  }
})

test_that("an interval that reaches the end of the grid stops there", {
  heights <- seq(0, 5, by = 0.1)
  result <- edger_evidence_interval(heights, -heights^2 / 2)
  expect_equal(result[["lower"]], 0)
  expect_equal(result[["upper"]], sqrt(qchisq(0.95, 1)), tolerance = 0.01)
})

test_that("the curve at given totals is the curve of the fit, also if all genes have the same total", {
  totals <- c(g1 = 3, g2 = 50, g3 = 4000)
  expression <- edger_standardize_expression(totals, rep(TRUE, 3), EDGER_CONSTANTS)
  prior <- list(curve = c(m0 = -2, m1 = -0.5, m2 = 0.1), expression_center = expression$center,
                expression_scale = expression$scale)
  expect_equal(edger_curve_at_umis(prior, unname(totals), EDGER_CONSTANTS),
               exp(-2 - 0.5 * expression$z + 0.1 * expression$z^2))
  prior$expression_scale <- 0
  expect_equal(edger_curve_at_umis(prior, 50, EDGER_CONSTANTS), exp(-2))
})

data <- simulate_cells(n_genes = 120, seed = 4)
fit <- fit_edger(data$counts, data$metadata, settings = edger_settings(keep_likelihoods = TRUE))
fit_some <- function(genes) {
  fit_edger(data$counts[genes, , drop = FALSE], data$metadata, settings = edger_settings(keep_likelihoods = TRUE))
}
gene_umis <- Matrix::rowSums(data$counts)
draw <- function(...) {
  pdf(NULL)
  on.exit(dev.off())
  plot_edger_dispersions(...)
}

test_that("the evidence of a group equals a sum over all levels, with one and with two sets", {
  expect_length(fit$priors$cell$likelihoods, 1)
  expect_length(fit$priors$embryo$likelihoods, 2)
  interval_probability <- function(mean, sd, log_grid) {
    edges <- c(-Inf, (log_grid[-1] + log_grid[-length(log_grid)]) / 2, Inf)
    # Differences of upper tails above the mean, which would otherwise round to zero.
    from_upper_tails <- -diff(pnorm(edges, mean, sd, lower.tail = FALSE))
    ifelse(edges[-length(edges)] > mean, from_upper_tails, diff(pnorm(edges, mean, sd)))
  }
  for (name in c("cell", "embryo")) {
    prior <- fit$priors[[name]]
    log_grid <- log(EDGER_CONSTANTS[[paste0(name, "_dispersion_grid")]])
    log_heights <- prior$curve[["m0"]] + seq(-3, 3, length.out = 60)
    shifts <- c(0, prior$collection_shifts)
    # Evidence of every gene for every general level u.
    by_level <- 1
    for (h in seq_along(prior$likelihoods)) {
      kernel <- if (length(prior$likelihoods) == 1) {
        diag(length(log_grid))
      } else {
        sapply(log_grid + shifts[h], interval_probability, prior$spread_between_collections, log_grid)
      }
      by_level <- by_level * prior$likelihoods[[h]] %*% kernel
    }
    members <- which(gene_umis >= 50)
    log_evidence <- vapply(log_heights, function(height) {
      sum(log(by_level[members, ] %*% interval_probability(height, prior$spread_between_genes, log_grid)))
    }, numeric(1))
    result <- edger_curve_evidence(fit, name, group_limits = c(50, Inf), heights = exp(log_heights))
    expect_equal(result$n_genes, length(members))
    curve <- splinefun(log_heights, log_evidence, method = "natural")
    fine <- seq(min(log_heights), max(log_heights), by = 0.001)
    expect_equal(log(result$best), fine[which.max(curve(fine))], tolerance = 0.002)
    ends <- curve(log(c(result$lower_95, result$upper_95)))
    expect_equal(max(curve(fine)) - ends, rep(qchisq(0.95, 1) / 2, 2), tolerance = 1e-3)
  }
})

test_that("both dispersions are drawn, and the evidence is left out without likelihoods", {
  drawn <- draw(fit)
  expect_named(drawn, c("cell", "embryo"))
  expect_true(all(drawn$embryo$evidence$lower_95 <= drawn$embryo$evidence$best))
  expect_equal(nrow(drawn$cell$genes), sum(gene_umis >= 10))
  without <- fit
  without$priors$embryo$likelihoods <- NULL
  expect_null(draw(without)$embryo$evidence)
  expect_error(edger_curve_evidence(without, "embryo"), "keep_likelihoods")
})

test_that("a single gene can be drawn", {
  one <- fit_some(which.max(gene_umis))
  drawn <- draw(one)
  expect_equal(nrow(drawn$cell$genes), 1)
  expect_equal(drawn$embryo$evidence$n_genes, 1)
})

test_that("few UMIs give an empty panel or a clear message", {
  sparse <- simulate_cells(n_genes = 400, cells_per_embryo = 2, seed = 5)
  sparse_umis <- Matrix::rowSums(sparse$counts)
  few <- fit_edger(sparse$counts[sparse_umis > 0 & sparse_umis < 10, ], sparse$metadata,
                   settings = edger_settings(keep_likelihoods = TRUE))
  expect_equal(nrow(edger_curve_evidence(few, "cell")), 0)
  expect_equal(nrow(draw(few, min_umis = 1)$cell$evidence), 0)
  expect_error(draw(few), "at least 10 UMIs")
  expect_error(draw(fit, min_umis = 1e9), "No fitted gene")
  original <- fit_edger(data$counts, data$metadata, original_edger(), supplied_genes = rownames(data$counts))
  expect_error(draw(original), "no learned dispersions")
})
