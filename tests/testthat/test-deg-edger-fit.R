# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

data <- simulate_cells(n_genes = 250, changed_genes = 1:20, fold_change = 4, seed = 2)
improved <- fit_edger(data$counts, data$metadata, settings = edger_settings(keep_likelihoods = TRUE),
                      identifiers = list(source = "simulated"))

test_that("a fit has its nine parts, and every gene has one row", {
  expect_s3_class(improved, "edger_fit")
  expect_named(improved, c("results", "cell_variance", "embryo_variance", "priors", "normalization",
                           "design", "diagnostics", "settings", "provenance"))
  expect_equal(improved$results$gene_id, rownames(data$counts))
  expect_equal(is.na(improved$results$not_tested_reason), improved$results$eligible)
  expect_equal(is.na(improved$results$adjusted_p_value), !improved$results$eligible)
})

test_that("planted changes are found and few others", {
  hit <- improved$results$adjusted_p_value <= 0.05 & improved$results$eligible
  expect_gt(sum(hit[1:20]), 15)
  expect_lt(sum(hit[-(1:20)]), 6)
  expect_equal(median(improved$results$log2_fold_change[1:20]), 2, tolerance = 0.2)
})

test_that("with both dispersions off, the test is exactly edgeR", {
  supplied <- rownames(data$counts)[1:200]
  fit <- fit_edger(data$counts, data$metadata, original_edger(), supplied_genes = supplied)
  inputs <- edger_prepare_inputs(data$counts, data$metadata)
  group <- as.numeric(inputs$embryos$is_knockout)
  design <- model.matrix(~ factor(inputs$embryos$collection) + group)
  direct <- edgeR::DGEList(inputs$embryo_counts[supplied, ], lib.size = inputs$embryos$total_umis)
  direct <- edgeR::glmQLFTest(edgeR::glmQLFit(direct, design, robust = TRUE, legacy = FALSE), coef = ncol(design))$table
  expect_equal(fit$results$p_value[1:200], direct$PValue, tolerance = 1e-12)
  expect_equal(fit$results$log2_fold_change[1:200], direct$logFC, tolerance = 1e-12)
  expect_equal(fit$results$adjusted_p_value[1:200], p.adjust(direct$PValue, "BH"), tolerance = 1e-12)
  expect_false(any(fit$results$eligible[201:250]))
  expect_null(fit$cell_variance)
  expect_match(fit$diagnostics$absent_parts[["cell_variance"]], "no cell part")
})

test_that("original edgeR works without collections, and with a collection of controls only", {
  genes <- rownames(data$counts)
  direct <- function(inputs, design) {
    counts <- edgeR::DGEList(inputs$embryo_counts, lib.size = inputs$embryos$total_umis)
    edgeR::glmQLFTest(edgeR::glmQLFit(counts, design, robust = TRUE, legacy = FALSE), coef = ncol(design))$table$PValue
  }
  inputs <- edger_prepare_inputs(data$counts, data$metadata)
  group <- as.numeric(inputs$embryos$is_knockout)
  fit <- fit_edger(data$counts, data$metadata, original_edger(collection_effect = FALSE), genes)
  expect_equal(fit$results$p_value, direct(inputs, model.matrix(~ group)), tolerance = 1e-12)

  metadata <- data$metadata
  controls <- unique(metadata$embryo[metadata$group == "control"])
  metadata$collection[metadata$embryo %in% controls[1:2]] <- "controls only"
  inputs <- edger_prepare_inputs(data$counts, metadata)
  group <- as.numeric(inputs$embryos$is_knockout)
  fit <- fit_edger(data$counts, metadata, original_edger(), genes)
  expect_equal(fit$results$p_value, direct(inputs, model.matrix(~ factor(inputs$embryos$collection) + group)), tolerance = 1e-12)
})

test_that("supplied genes without UMIs count as tests", {
  counts <- data$counts
  counts[250, ] <- 0
  counts <- Matrix::drop0(counts)
  fit <- fit_edger(counts, data$metadata, original_edger(), supplied_genes = rownames(counts))
  expect_equal(fit$results$not_tested_reason[250], "no UMIs")
  expect_equal(fit$results$adjusted_p_value[1:249], p.adjust(fit$results$p_value[1:249], "BH", n = 250))
})

test_that("the components can be switched one by one", {
  genes <- rownames(data$counts)
  embryo_only <- fit_edger(data$counts, data$metadata, edger_settings(cell_dispersion = FALSE, gene_filter = "supplied"), genes)
  expect_null(embryo_only$cell_variance)
  expect_true(all(embryo_only$results$eligible))
  # Without the cell part, its variability is counted between embryos.
  expect_gt(median(embryo_only$embryo_variance$estimate), median(improved$embryo_variance$estimate))
  no_filter <- fit_edger(data$counts, data$metadata, settings = edger_settings(gene_filter = "none"))
  expect_equal(no_filter$results$p_value, improved$results$p_value)
  expect_true(all(no_filter$results$eligible))
})

test_that("an untestable comparison returns a fit that says why", {
  metadata <- data$metadata
  metadata$collection <- metadata$group
  fit <- fit_edger(data$counts, metadata)
  expect_false(any(fit$results$eligible))
  expect_match(fit$results$not_tested_reason[1], "no collection holds both")
  expect_output(print(fit), "0 tested")
})

test_that("fewer than 20 supplied genes: priors from all genes, with a warning", {
  few <- rownames(data$counts)[1:15]
  expect_warning(
    fit <- fit_edger(data$counts, data$metadata, edger_settings(gene_filter = "supplied"), few),
    "Only 15 supplied genes"
  )
  expect_true(fit$priors$used_all_genes_instead)
  expect_equal(fit$priors$n_supplied_genes, 15)
  expect_equal(fit$priors$n_genes_available, 250)
  expect_match(fit$diagnostics$warnings, "Only 15 supplied genes")
  expect_equal(fit$results$p_value, improved$results$p_value)
  expect_equal(sum(fit$results$eligible), 15)
})

test_that("a gene whose fit did not converge is never a discovery", {
  inputs <- edger_prepare_inputs(data$counts[1:3, ], data$metadata)
  statistics <- data.frame(gene_id = rownames(data$counts)[1:3], p_value = c(1e-9, 1e-9, NaN),
                           converged = c(TRUE, FALSE, FALSE))
  inference <- list(statistics = statistics, not_fitted_reason = rep("no UMIs", 3))
  settings <- edger_resolve_settings(edger_settings(gene_filter = "none"))
  results <- edger_make_results(inputs, inference, settings, NULL)
  expect_equal(results$eligible, c(TRUE, FALSE, FALSE))
  expect_equal(results$not_tested_reason[2:3], rep("fit did not converge", 2))
  expect_equal(results$adjusted_p_value, c(1e-9, NA, NA))
})

test_that("one embryo per group in the shared collection: all embryos are used", {
  metadata <- data$metadata
  metadata$collection[metadata$embryo %in% c("embryo_01", "embryo_07")] <- "shared"
  metadata$collection[metadata$group == "control" & metadata$collection != "shared"] <- "c"
  kept <- metadata$group == "control" | metadata$collection == "shared"
  fit <- fit_edger(data$counts[, kept], metadata[kept, ])
  expect_equal(fit$design$shared_collections, "shared")
  expect_true(all(fit$design$embryos$tested))
  expect_true(any(is.finite(fit$results$p_value)))
})

test_that("the order of genes and cells does not change the result", {
  set.seed(7)
  genes <- sample(nrow(data$counts))
  cells <- sample(ncol(data$counts))
  shuffled <- fit_edger(data$counts[genes, cells], data$metadata[cells, ])
  row <- match(improved$results$gene_id, shuffled$results$gene_id)
  expect_equal(shuffled$results$p_value[row], improved$results$p_value, tolerance = 1e-6)
})

test_that("a saved fit can be read again and redrawn without the data", {
  path <- tempfile(fileext = ".rds")
  write_edger_fit(improved, path)
  loaded <- read_edger_fit(path)
  expect_equal(loaded, improved)
  pdf(NULL)
  on.exit(dev.off())
  drawn <- plot_edger_dispersions(loaded)
  expect_named(drawn, c("cell", "embryo"))
  expect_true(all(drawn$cell$evidence$lower_95 <= drawn$cell$evidence$best))
  expect_false(file.exists(paste0(path, ".partial")))
  loaded$priors$cell$likelihoods <- NULL
  expect_error(edger_curve_evidence(loaded, "cell"), "keep_likelihoods")
})

test_that("the checksum of the code covers the module and nothing else around it", {
  copy <- copy_module()
  # Variables of the user, and functions of a package that holds the module, do not count ...
  assign("file", 1, copy)
  assign("t", function(x) x, copy)
  assign("median", function(x) x, copy)
  lockEnvironment(copy, bindings = TRUE)
  expect_equal(copy$edger_code_md5(), improved$provenance$code_md5)
  # ... but any function or constant of the module does.
  changed <- copy_module()
  assign("edger_curve_height", function(z, prior_parameters) 0, changed)
  expect_false(changed$edger_code_md5() == improved$provenance$code_md5)
})

test_that("original edgeR reports genes without a finite p-value like the improved method", {
  copy <- copy_module()
  original <- copy$edger_test_quasi_likelihood
  assign("edger_test_quasi_likelihood", function(...) {
    test <- original(...)
    test$table$p_value[3] <- NaN
    test
  }, copy)
  genes <- rownames(data$counts)
  expect_warning(fit <- copy$fit_edger(data$counts, data$metadata, original_edger(), supplied_genes = genes),
                 "did not converge for 1 genes")
  expect_equal(fit$diagnostics$genes_not_converged, genes[3])
  expect_equal(fit$results$not_tested_reason[3], "fit did not converge")
  expect_equal(sum(fit$results$eligible), 249)
  expect_named(fit$priors, c("cell", "embryo", "quasi_dispersion"))
  expect_null(fit$priors$embryo)
})

test_that("the uncertainty of the effect's variance is stored and gives the degrees of freedom", {
  U <- improved$embryo_variance$log_variance_uncertainty
  row <- match(improved$embryo_variance$gene_id, improved$results$gene_id)
  expect_equal(2 * limma::trigammaInverse(U), improved$results$degrees_of_freedom[row])
})

test_that("print and summary work, and the provenance is complete", {
  expect_output(print(improved), "250 genes")
  expect_output(print(summary(improved)), "Learned priors")
  expect_equal(improved$provenance$packages[["edgeR"]], "4.4.2")
  expect_match(improved$provenance$code_md5, "^[0-9a-f]{32}$")
  expect_equal(improved$provenance$identifiers$source, "simulated")
  again <- fit_edger(data$counts, data$metadata)
  expect_equal(again$provenance$input_md5, improved$provenance$input_md5)
})
