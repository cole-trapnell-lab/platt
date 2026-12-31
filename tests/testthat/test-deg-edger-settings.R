# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

test_that("the default settings are the benchmarked method", {
  settings <- edger_resolve_settings(edger_settings())
  expect_true(settings$embryo_dispersion)
  expect_true(settings$cell_dispersion)
  expect_equal(settings$variance_model, "cell_embryo")
  expect_equal(settings$gene_filter, "detectable_fold_change")
  expect_equal(settings$knockout_effect, "shared")
  expect_true(settings$validated)
  expect_equal(settings$validated_as, "default")
})

test_that("each part can be switched off, and the rest follows", {
  original <- edger_resolve_settings(original_edger())
  expect_equal(original$variance_model, "quasi_likelihood")
  expect_equal(original$gene_filter, "supplied")
  expect_equal(original$priors_learned_from, "supplied_genes")
  expect_true(original$validated)

  embryo_step <- edger_resolve_settings(edger_settings(cell_dispersion = FALSE, gene_filter = "supplied"))
  expect_equal(embryo_step$variance_model, "embryo")
  expect_true(embryo_step$validated)
  expect_true(edger_resolve_settings(edger_settings(gene_filter = "supplied"))$validated)
})

test_that("combinations that were not benchmarked run, but say so", {
  expect_false(edger_resolve_settings(edger_settings(gene_filter = "none"))$validated)
  expect_false(edger_resolve_settings(edger_settings(cell_dispersion = FALSE))$validated)
  expect_false(edger_resolve_settings(edger_settings(detectable_fold_change = 2))$validated)
  expect_equal(edger_resolve_settings(edger_settings(detectable_fold_change = 2))$constants$detectable_fold_change, 2)
  # Settings that do not change a result do not count.
  expect_true(edger_resolve_settings(edger_settings(keep_likelihoods = TRUE))$validated)
  expect_true(edger_resolve_settings(edger_settings(detectable_fold_change = 4L))$validated)
})

test_that("impossible settings stop with the reason", {
  expect_error(edger_resolve_settings(list()), "must come from edger_settings")
  expect_error(edger_settings(embryo_dispersion = FALSE), "set both to FALSE")
  expect_error(edger_settings(gene_filter = "umis"), "gene_filter must be one of")
  expect_error(original_edger(gene_filter = "detectable_fold_change"), "needs the variability")
  expect_error(original_edger(gene_filter = "supplied", priors_learned_from = "all_genes"), "exactly the genes it tests")
  expect_error(edger_settings(collection_effect = FALSE), "must be TRUE")
  expect_error(edger_settings(knockout_effect = "over_time"), "knockout_effect must be one of")
  expect_error(edger_settings(detectable_fold_change = 1), "larger than 1")
  expect_error(edger_settings(keep_likelihoods = NA), "TRUE or FALSE")
})

test_that("settings of the wrong type stop", {
  expect_error(edger_settings(collection_effect = 1), "logical")
  expect_error(edger_settings(cell_dispersion = "yes"), "logical")
  expect_error(edger_settings(gene_filter = TRUE), "character")
  expect_error(edger_settings(detectable_fold_change = "4"), "one number")
})

test_that("the pinned versions are in use", {
  expect_equal(edger_check_versions(), EDGER_PINNED_VERSIONS)
})
