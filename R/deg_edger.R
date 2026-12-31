# The entry point, fit_edger(), and the object it returns.


#' Test the knockout effect on every gene, in one cell type
#'
#' One call is one cell type in one comparison. The function needs only a count matrix and a table
#' of cells; it knows nothing about pipelines, single-cell objects or files.
#'
#' ```
#' How a gene flows through `method = "edger_improved"` (Methods step numbers in brackets):
#'   [1] its UMIs are added up per embryo                              deg_edger_inputs.R
#'   [2] C_g, variability between cells, from its single-cell counts    deg_edger_cell_variance.R
#'   [3] B_g, variability between embryos, from its embryo totals       deg_edger_embryo_variance.R
#'       (in 2 and 3, noisy genes are pulled toward the learned curve)  deg_edger_learned_prior.R
#'   [4] fold change, likelihood ratio, degrees of freedom, p-value     deg_edger_test.R
#'   [5] is there enough information to test it?                        deg_edger_gene_filter.R
#'       Benjamini-Hochberg over the tested genes                       this file
#' `method = "edger"` replaces 2 to 4 by edgeR's own test                deg_edger_quasi_likelihood.R
#' ```
#'
#' @param counts Sparse matrix (dgCMatrix) of UMI counts, genes x cells, with gene and cell ids.
#' @param metadata Data frame, one row per cell in the order of `counts`: `cell`, `embryo`, `group`
#'   ("knockout" or "control"), `collection`, `total_umis` (the cell's UMIs over all genes).
#' @param method "edger" (original edgeR) or "edger_improved".
#' @param settings From edger_settings(); replaces parts of the method's preset.
#' @param supplied_genes Gene ids, needed if the settings use a supplied gene list.
#' @param identifiers Named list that says what the data are (dataset, knockout, cell type, ...).
#'   Stored in the fit and not used otherwise.
#'
#' @return An object of class "edger_fit", a list of nine parts:
#'   `results`          one row per gene of `counts` (see edger_make_results())
#'   `cell_variance`    C_g with its uncertainty and the learned curve (edger_summarize_dispersion())
#'   `embryo_variance`  B_g, the same, with the value used in the test and U_g, the uncertainty of the
#'                      log variance of the effect (`log_variance_uncertainty`). For original edgeR
#'                      instead the common dispersion and the gene's quasi-dispersion.
#'                      Both tables hold only the genes that were fitted; match them by `gene_id`.
#'   `priors`           `cell` and `embryo`: learned curves, spreads and collection shifts, and how
#'                      many genes they come from. For original edgeR both are NULL, and
#'                      `quasi_dispersion` holds edgeR's own prior.
#'   `normalization`    embryo totals and offsets, cell totals, effective numbers of cells
#'   `design`           embryos, collections, which are shared, design matrices
#'   `diagnostics`      convergence, search of the priors, warnings, numerical checks
#'   `settings`         every setting and constant that was used
#'   `provenance`       versions, code hash, input checksums
#'   A part that does not exist for the method is NULL, and a column of `results` is NA.
#'   `diagnostics$absent_parts` says why.
#'
#' If the comparison cannot be tested (for example, no collection with both groups), a fit is still
#' returned: no gene is eligible and `not_tested_reason` says why. Wrong input or a failed estimation
#' stops with an error.
#' @export
fit_edger <- function(counts, metadata, method = "edger_improved", settings = edger_settings(),
                      supplied_genes = NULL, identifiers = list()) {
  edger_check_versions()
  settings <- edger_resolve_settings(method, settings)
  inputs <- edger_prepare_inputs(counts, metadata)
  edger_check_supplied_genes(supplied_genes, rownames(counts), settings)
  collected_warnings <- character(0)
  keep_warning <- function(warning) {
    collected_warnings <<- c(collected_warnings, conditionMessage(warning))
  }

  not_testable <- edger_reason_not_testable(inputs$embryos, settings$collection_effect)
  inference <- withCallingHandlers(
    if (!is.na(not_testable)) {
      edger_no_inference(rownames(counts), not_testable)
    } else if (settings$variance_model == "quasi_likelihood") {
      edger_infer_quasi_likelihood(inputs, settings, supplied_genes)
    } else {
      edger_infer_learned_variances(inputs, settings, supplied_genes)
    },
    warning = keep_warning
  )

  fit <- list(
    results = edger_make_results(inputs, inference, settings, supplied_genes),
    cell_variance = inference$cell_variance,
    embryo_variance = inference$embryo_variance,
    priors = inference$priors,
    normalization = edger_describe_normalization(inputs, metadata),
    design = edger_describe_design(inputs$embryos, inference$test_embryos, settings),
    diagnostics = c(inference$diagnostics, list(warnings = collected_warnings)),
    settings = settings,
    provenance = edger_describe_provenance(counts, metadata, supplied_genes, identifiers)
  )
  structure(fit, class = "edger_fit")
}


#' Original edgeR for the supplied genes, or for all genes with UMIs
#'
#' All embryos enter the fit, also those of collections without knockout embryos.
#' @noRd
edger_infer_quasi_likelihood <- function(inputs, settings, supplied_genes) {
  gene_ids <- rownames(inputs$embryo_counts)
  wanted <- if (is.null(supplied_genes)) rep(TRUE, length(gene_ids)) else gene_ids %in% supplied_genes
  fitted <- wanted & rowSums(inputs$embryo_counts) > 0
  all_embryos <- rep(TRUE, nrow(inputs$embryos))
  if (!any(fitted)) {
    return(edger_no_inference(gene_ids, "no UMIs"))
  }

  design <- edger_design_matrix(inputs$embryos, settings$collection_effect)
  test <- edger_test_quasi_likelihood(inputs$embryo_counts[fitted, , drop = FALSE], inputs$embryos, design)

  statistics <- test$table
  statistics$gene_id <- gene_ids[fitted]
  statistics$standard_error <- NA_real_
  statistics$converged <- is.finite(statistics$p_value)
  edger_warn_not_converged(statistics$converged)
  list(
    statistics = statistics,
    not_fitted_reason = ifelse(wanted, "no UMIs", "not in the supplied gene list"),
    test_embryos = all_embryos,
    cell_variance = NULL,
    embryo_variance = data.frame(
      gene_id = gene_ids[fitted],
      common_dispersion = test$table$common_dispersion,
      quasi_dispersion = test$table$quasi_dispersion,
      stringsAsFactors = FALSE
    ),
    priors = list(cell = NULL, embryo = NULL, quasi_dispersion = test$prior),
    diagnostics = list(
      absent_parts = c(
        cell_variance = "edgeR's quasi-likelihood test sees only embryo totals; it has no cell part",
        standard_error = "edgeR does not report the standard error of the fold change",
        smallest_detectable_fold_change = "needs the variability between embryos and cells"
      ),
      genes_not_converged = statistics$gene_id[!statistics$converged],
      numerical_checks = c(genes_fitted = sum(fitted), genes_not_converged = sum(!statistics$converged))
    )
  )
}


#' Improved edgeR: learn C and B, then test every gene
#'
#' Every gene with a UMI in the shared collections is fitted, also those that the gene filter will
#' leave out, so that the priors describe all genes. Genes that have UMIs only in other collections
#' are left out on purpose: they cannot be tested, and the method was benchmarked without them.
#' @noRd
edger_infer_learned_variances <- function(inputs, settings, supplied_genes) {
  constants <- settings$constants
  gene_ids <- rownames(inputs$embryo_counts)
  shared <- inputs$embryos$in_shared_collection
  fitted <- rowSums(inputs$embryo_counts[, shared, drop = FALSE]) > 0
  if (!any(fitted)) {
    return(edger_no_inference(gene_ids, "no UMIs in the shared collections"))
  }
  inputs <- edger_keep_genes(inputs, fitted)
  gene_ids <- gene_ids[fitted]

  learning <- edger_genes_to_learn_from(gene_ids, settings, supplied_genes)
  expression <- edger_standardize_expression(rowSums(inputs$embryo_counts), learning$learn_from, constants)

  # Step 2: variability between cells.
  if (settings$variance_model == "cell_embryo") {
    cell <- edger_estimate_cell_dispersion(inputs, expression, constants)
    cell_variance <- edger_summarize_dispersion(gene_ids, cell, constants$cell_dispersion_grid)
    cell_dispersion <- cell_variance$estimate
  } else {
    cell <- NULL
    cell_variance <- NULL
    cell_dispersion <- numeric(length(gene_ids))
  }

  # Step 3: variability between embryos.
  embryo <- edger_estimate_embryo_dispersion(inputs, cell_dispersion, expression, constants)
  embryo_variance <- edger_summarize_dispersion(gene_ids, embryo, constants$embryo_dispersion_grid)

  # Step 4: the test.
  test_embryos <- edger_select_test_embryos(inputs$embryos)
  statistics <- edger_test_knockout_effect(
    embryo_counts = inputs$embryo_counts[, test_embryos, drop = FALSE],
    embryos = inputs$embryos[test_embryos, ],
    embryo_posterior = embryo$posterior,
    cell_dispersion = cell_dispersion,
    cell_posterior = cell$posterior,
    constants = constants
  )
  statistics$gene_id <- gene_ids
  edger_warn_not_converged(statistics$converged)
  embryo_variance$used_in_test <- statistics$embryo_dispersion
  embryo_variance$log_variance_uncertainty <- statistics$log_variance_uncertainty

  # Step 5: the information available for each gene.
  statistics$filter_standard_error <- edger_filter_standard_error(
    inputs$embryo_counts[, shared, drop = FALSE],
    inputs$embryos[shared, ],
    embryo_dispersion = statistics$embryo_dispersion,
    cell_dispersion = cell_dispersion,
    constants = constants
  )

  absent_parts <- character(0)
  if (is.null(cell)) {
    absent_parts <- c(cell_variance = "variance_model \"embryo\" has no cell part (C = 0)")
  }
  list(
    statistics = statistics,
    not_fitted_reason = rep("no UMIs in the shared collections", length(fitted)),
    test_embryos = test_embryos,
    cell_variance = cell_variance,
    embryo_variance = embryo_variance,
    priors = list(
      cell = edger_keep_prior(cell, settings),
      embryo = edger_keep_prior(embryo, settings),
      n_genes_available = sum(learning$learn_from),
      n_supplied_genes = learning$n_supplied_genes,
      used_all_genes_instead = learning$used_all_genes_instead
    ),
    diagnostics = list(
      absent_parts = absent_parts,
      prior_search = list(cell = cell$search, embryo = embryo$search),
      genes_not_converged = gene_ids[!statistics$converged],
      numerical_checks = c(
        genes_fitted = length(gene_ids),
        genes_not_converged = sum(!statistics$converged),
        largest_posterior_sum_error = max(
          abs(rowSums(embryo$posterior) - 1),
          if (is.null(cell)) 0 else abs(rowSums(cell$posterior) - 1)
        ),
        largest_prior_gradient = max(embryo$search$largest_gradient, cell$search$largest_gradient)
      )
    )
  )
}


#' One warning with the number of genes that will not be tested because their fit failed
#' @noRd
edger_warn_not_converged <- function(converged) {
  if (!all(converged)) {
    warning("The fit did not converge for ", sum(!converged), " genes. They are not tested.", call. = FALSE)
  }
}


#' The genes from which the curves and spreads are learned
#'
#' With fewer than 20 supplied genes, all fitted genes are used instead, with a warning: so few genes
#' cannot describe a curve and a spread.
#'
#' @return A list: `learn_from` (logical, one per fitted gene), `n_supplied_genes` (supplied genes that
#'   were fitted; NA if the settings do not use them) and `used_all_genes_instead`.
#' @noRd
edger_genes_to_learn_from <- function(gene_ids, settings, supplied_genes) {
  all_genes <- rep(TRUE, length(gene_ids))
  if (settings$priors_learned_from == "all_genes") {
    return(list(learn_from = all_genes, n_supplied_genes = NA_integer_, used_all_genes_instead = FALSE))
  }
  is_supplied <- gene_ids %in% supplied_genes
  too_few <- sum(is_supplied) < settings$constants$min_supplied_genes_to_learn_from
  if (too_few) {
    warning("Only ", sum(is_supplied), " supplied genes have UMIs in the shared collections. ",
            "The priors are learned from all ", length(gene_ids), " genes instead.", call. = FALSE)
  }
  list(
    learn_from = if (too_few) all_genes else is_supplied,
    n_supplied_genes = sum(is_supplied),
    used_all_genes_instead = too_few
  )
}


#' The learned settings, and the gene likelihoods if they are wanted
#' @noRd
edger_keep_prior <- function(learned, settings) {
  if (is.null(learned)) {
    return(NULL)
  }
  prior <- learned$prior
  if (settings$keep_likelihoods) {
    prior$likelihoods <- learned$likelihoods
  }
  prior
}


#' What is returned when nothing can be estimated
#' @noRd
edger_no_inference <- function(gene_ids, reason) {
  list(
    statistics = NULL,
    not_fitted_reason = rep(reason, length(gene_ids)),
    test_embryos = NULL,
    cell_variance = NULL,
    embryo_variance = NULL,
    priors = NULL,
    diagnostics = list(absent_parts = c(cell_variance = reason, embryo_variance = reason, priors = reason))
  )
}


#' One row per gene of the input
#'
#' Columns:
#'   gene_id
#'   log2_fold_change                 knockout against control
#'   standard_error                   of the log2 fold change in the test, within collections, if
#'                                    nothing changed (NA for edgeR). Not the SE of the gene filter.
#'   test_statistic, degrees_of_freedom, p_value
#'   adjusted_p_value                 Benjamini-Hochberg over the eligible genes; NA for the others
#'   eligible                         was the gene tested?
#'   not_tested_reason                NA if eligible
#'   smallest_detectable_fold_change  exp(3.29 SE), with SE from edger_filter_standard_error():
#'                                    natural log, pooled over collections, medians of similar genes
#'                                    (NA for edgeR)
#'   gene_umis, gene_umis_knockout    UMIs of the gene in the shared collections (T_g)
#'   gene_umis_all_embryos            UMIs of the gene in all embryos
#'
#' A gene that was fitted but is not eligible keeps its fold change and p-value for inspection. It
#' has no adjusted p-value and can never be a discovery. The same holds for a gene whose fit did not
#' converge.
#'
#' With a supplied gene list, the number of tests is the number of supplied genes, also if some have
#' no UMIs. They count as p = 1, so the list alone fixes the number of tests.
#' @noRd
edger_make_results <- function(inputs, inference, settings, supplied_genes) {
  gene_ids <- rownames(inputs$embryo_counts)
  shared <- inputs$embryos$in_shared_collection
  statistics <- inference$statistics
  row <- match(gene_ids, statistics$gene_id)
  take <- function(column) {
    if (is.null(statistics[[column]])) rep(NA_real_, length(gene_ids)) else statistics[[column]][row]
  }

  results <- data.frame(
    gene_id = gene_ids,
    log2_fold_change = take("log2_fold_change"),
    standard_error = take("standard_error"),
    test_statistic = take("test_statistic"),
    degrees_of_freedom = take("degrees_of_freedom"),
    p_value = take("p_value"),
    adjusted_p_value = NA_real_,
    eligible = !is.na(row),
    not_tested_reason = ifelse(is.na(row), inference$not_fitted_reason, NA_character_),
    smallest_detectable_fold_change = NA_real_,
    gene_umis = rowSums(inputs$embryo_counts[, shared, drop = FALSE]),
    gene_umis_knockout = rowSums(inputs$embryo_counts[, shared & inputs$embryos$is_knockout, drop = FALSE]),
    gene_umis_all_embryos = rowSums(inputs$embryo_counts),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  did_not_converge <- results$eligible & !(statistics$converged[row] %in% TRUE)
  results <- edger_exclude_genes(results, did_not_converge, "fit did not converge")

  if (!is.null(statistics$filter_standard_error)) {
    filter <- edger_filter_genes(take("filter_standard_error"), settings$constants)
    results$smallest_detectable_fold_change <- filter$smallest_detectable_fold_change
    if (settings$gene_filter == "detectable_fold_change") {
      reason <- sprintf("a %g-fold change could not be detected", settings$constants$detectable_fold_change)
      results <- edger_exclude_genes(results, results$eligible & !filter$eligible, reason)
    }
  }
  if (settings$gene_filter == "supplied") {
    not_supplied <- results$eligible & !(gene_ids %in% supplied_genes)
    results <- edger_exclude_genes(results, not_supplied, "not in the supplied gene list")
    n_tests <- length(unique(supplied_genes))
  } else {
    n_tests <- sum(results$eligible)
  }
  eligible <- results$eligible
  results$adjusted_p_value[eligible] <- stats::p.adjust(results$p_value[eligible], method = "BH", n = n_tests)
  results
}


#' @noRd
edger_exclude_genes <- function(results, excluded, reason) {
  results$eligible[excluded] <- FALSE
  results$not_tested_reason[excluded] <- reason
  results
}


#' Totals and offsets
#'
#' The only scaling is by UMI totals: s_ij for a cell, S_i for an embryo. `offset` is log S_i.
#' `size_factor` is s_ij divided by the mean over cells; it is given for inspection, the
#' calculations use the totals.
#' @noRd
edger_describe_normalization <- function(inputs, metadata) {
  embryos <- inputs$embryos
  list(
    embryos = data.frame(
      embryo = embryos$embryo,
      total_umis = embryos$total_umis,
      offset = log(embryos$total_umis),
      n_cells = embryos$n_cells,
      effective_cells = embryos$effective_cells,
      stringsAsFactors = FALSE
    ),
    cells = data.frame(
      cell = as.character(metadata$cell),
      embryo = as.character(metadata$embryo),
      total_umis = inputs$cell_total_umis,
      size_factor = inputs$cell_total_umis / mean(inputs$cell_total_umis),
      stringsAsFactors = FALSE
    )
  )
}


#' Embryos, collections and design matrices
#'
#' `tested` marks the embryos whose counts enter the final test. `with_effect` and `without_effect`
#' are the design matrices of the two models that are compared there.
#' @noRd
edger_describe_design <- function(embryos, test_embryos, settings) {
  tested <- if (is.null(test_embryos)) rep(FALSE, nrow(embryos)) else test_embryos
  with_effect <- NULL
  if (any(tested)) {
    with_effect <- edger_design_matrix(embryos[tested, ], settings$collection_effect)
  }
  list(
    embryos = cbind(
      embryos[, c("embryo", "collection", "is_knockout", "in_shared_collection", "n_cells")],
      tested = tested
    ),
    shared_collections = unique(embryos$collection[embryos$in_shared_collection]),
    other_collections = unique(embryos$collection[!embryos$in_shared_collection]),
    with_effect = with_effect,
    without_effect = if (is.null(with_effect)) NULL else with_effect[, -ncol(with_effect), drop = FALSE]
  )
}


#' Print a short description of a fit
#'
#' @param x An edger_fit.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @method print edger_fit
#' @exportS3Method print edger_fit
print.edger_fit <- function(x, ...) {
  embryos <- x$design$embryos
  tested <- x$results$eligible
  cat("edger_fit: method \"", x$settings$method, "\", variance model \"", x$settings$variance_model,
      "\", gene filter \"", x$settings$gene_filter, "\"\n", sep = "")
  if (x$settings$validated) {
    cat("  benchmarked combination: ", x$settings$validated_as, "\n", sep = "")
  } else {
    cat("  this combination of settings was NOT benchmarked\n")
  }
  if (length(x$provenance$identifiers) > 0) {
    identifiers <- unlist(x$provenance$identifiers)
    cat("  data: ", paste(names(identifiers), identifiers, sep = " = ", collapse = ", "), "\n", sep = "")
  }
  cat(sprintf("  %d knockout and %d control embryos, %d cells, %d collections (%d shared)\n",
              sum(embryos$is_knockout), sum(!embryos$is_knockout), sum(embryos$n_cells),
              length(unique(embryos$collection)), length(x$design$shared_collections)))
  cat(sprintf("  %d genes, %d tested, %d with adjusted p <= 0.05\n",
              length(tested), sum(tested), sum(x$results$adjusted_p_value <= 0.05, na.rm = TRUE)))
  invisible(x)
}


#' Summarize a fit: what was learned, why genes were not tested, and whether the numerics are sound
#'
#' @param object An edger_fit.
#' @param ... Not used.
#' @return A list of class "summary.edger_fit": `fit`, `priors` (one row per learned dispersion),
#'   `not_tested` (number of genes per reason), `numerical_checks` and `warnings`.
#' @method summary edger_fit
#' @exportS3Method summary edger_fit
summary.edger_fit <- function(object, ...) {
  prior_row <- function(name) {
    prior <- object$priors[[name]]
    if (is.null(prior)) {
      return(NULL)
    }
    data.frame(
      dispersion = name,
      median_at_mean_expression = exp(prior$curve[["m0"]]),
      slope = prior$curve[["m1"]],
      curvature = prior$curve[["m2"]],
      spread_between_genes = prior$spread_between_genes,
      spread_between_collections = prior$spread_between_collections
    )
  }
  structure(
    list(
      fit = object,
      priors = rbind(prior_row("cell"), prior_row("embryo")),
      not_tested = sort(table(object$results$not_tested_reason), decreasing = TRUE),
      numerical_checks = object$diagnostics$numerical_checks,
      warnings = unique(object$diagnostics$warnings)
    ),
    class = "summary.edger_fit"
  )
}


#' Print the summary of a fit
#'
#' @param x From summary() of an edger_fit.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @method print summary.edger_fit
#' @exportS3Method print summary.edger_fit
print.summary.edger_fit <- function(x, ...) {
  print(x$fit)
  if (!is.null(x$priors)) {
    cat("\nLearned priors (squared coefficients of variation):\n")
    print(x$priors, row.names = FALSE, digits = 3)
  }
  if (length(x$not_tested) > 0) {
    cat("\nGenes not tested:\n")
    for (reason in names(x$not_tested)) {
      cat(sprintf("  %6d  %s\n", x$not_tested[[reason]], reason))
    }
  }
  if (!is.null(x$numerical_checks)) {
    cat("\nNumerical checks:\n")
    for (check in names(x$numerical_checks)) {
      cat(sprintf("  %-28s %s\n", check, format(x$numerical_checks[[check]], digits = 3)))
    }
  }
  if (length(x$warnings) > 0) {
    cat("\nWarnings:\n", paste0("  ", x$warnings, "\n"), sep = "")
  }
  invisible(x)
}


#' Save a fit to a file
#'
#' Writes under a temporary name first, so an interrupted run leaves no partial file.
#'
#' @param fit An edger_fit.
#' @param path File to write (.rds). An existing file is replaced.
#' @return `path`, invisibly.
#' @export
write_edger_fit <- function(fit, path) {
  stopifnot(inherits(fit, "edger_fit"))
  temporary_path <- paste0(path, ".partial")
  on.exit(unlink(temporary_path))
  saveRDS(fit, temporary_path)
  if (!file.rename(temporary_path, path)) {
    stop("Could not write ", path, ".", call. = FALSE)
  }
  invisible(path)
}


#' Read a saved fit
#'
#' @param path File from write_edger_fit(). Stops if it holds anything else.
#' @return The edger_fit.
#' @export
read_edger_fit <- function(path) {
  fit <- readRDS(path)
  if (!inherits(fit, "edger_fit")) {
    stop(path, " does not hold an edger_fit.", call. = FALSE)
  }
  fit
}
