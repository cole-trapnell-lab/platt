# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

test_that("presets are resolved and marked as validated", {
  improved <- edger_resolve_settings("edger_improved", edger_settings())
  expect_equal(improved$variance_model, "cell_embryo")
  expect_true(improved$validated)
  original <- edger_resolve_settings("edger", edger_settings())
  expect_equal(original$variance_model, "quasi_likelihood")
  expect_true(original$validated)
})

test_that("overrides are applied, and unbenchmarked combinations are marked", {
  embryo_step <- edger_resolve_settings("edger", edger_settings(variance_model = "embryo"))
  expect_true(embryo_step$validated)
  no_filter <- edger_resolve_settings("edger_improved", edger_settings(gene_filter = "none"))
  expect_false(no_filter$validated)
  twofold <- edger_resolve_settings("edger_improved", edger_settings(detectable_fold_change = 2))
  expect_false(twofold$validated)
  expect_equal(twofold$constants$detectable_fold_change, 2)
  # Keeping the likelihoods does not change the method.
  expect_true(edger_resolve_settings("edger_improved", edger_settings(keep_likelihoods = TRUE))$validated)
})

test_that("unknown values and impossible combinations stop", {
  expect_error(edger_resolve_settings("deseq", edger_settings()), "method must be one of")
  expect_error(edger_resolve_settings("edger", list()), "must come from edger_settings")
  expect_error(edger_resolve_settings("edger", edger_settings(gene_filter = "umis")), "gene_filter must be one of")
  expect_error(edger_resolve_settings("edger", edger_settings(gene_filter = "detectable_fold_change")),
               "cannot be combined")
  expect_error(edger_resolve_settings("edger", edger_settings(gene_filter = "none")), "exactly the genes it tests")
  expect_error(edger_resolve_settings("edger_improved", edger_settings(collection_effect = FALSE)), "must be TRUE")
  expect_error(edger_resolve_settings("edger_improved", edger_settings(detectable_fold_change = 1)), "larger than 1")
  expect_error(edger_resolve_settings("edger_improved", edger_settings(keep_likelihoods = NA)), "TRUE or FALSE")
  expect_error(edger_settings(cell_part = "none"), "unused argument")
})

test_that("settings of the wrong type stop, and whole numbers are the same setting", {
  expect_error(edger_resolve_settings("edger_improved", edger_settings(collection_effect = 1)), "logical")
  expect_error(edger_resolve_settings("edger_improved", edger_settings(gene_filter = TRUE)), "character")
  expect_error(edger_resolve_settings("edger_improved", edger_settings(detectable_fold_change = "4")), "one number")
  expect_true(edger_resolve_settings("edger_improved", edger_settings(detectable_fold_change = 4L))$validated)
})

test_that("the pinned versions are in use", {
  expect_equal(edger_check_versions(), EDGER_PINNED_VERSIONS)
})
