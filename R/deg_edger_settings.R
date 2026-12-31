# Settings, presets, numerical constants and the version check.
#
# A setting is named after the component it controls, so that each component can be switched on or
# off by itself: which variability is modelled, which genes are tested, whether collections have
# their own level, and which genes the priors are learned from.


# Package versions the module was benchmarked with (Bioconductor 3.20). edgeR 4.2.2 gives different
# p-values on the same input, so any other version is refused.
EDGER_PINNED_VERSIONS <- c(edgeR = "4.4.2", limma = "3.62.2")


# What each setting may be.
EDGER_SETTING_CHOICES <- list(

  # quasi_likelihood: original edgeR, one dispersion per cell type and a moderated quasi-dispersion.
  # embryo:           B_g, variability between embryos, learned across genes. No cell part.
  # cell_embryo:      B_g and C_g, variability between embryos and between cells.
  variance_model = c("quasi_likelihood", "embryo", "cell_embryo"),

  # supplied:               the caller names the genes (for example the genes that pass a pipeline's gates).
  # detectable_fold_change: genes for which a given fold change could be detected.
  # none:                   every gene with UMIs.
  gene_filter = c("supplied", "detectable_fold_change", "none"),

  # TRUE: each collection has its own expression level, so embryos are compared within collections.
  collection_effect = c(TRUE, FALSE),

  # Genes from which the priors (curve and spread) are learned.
  priors_learned_from = c("all_genes", "supplied_genes")
)


# The two main methods.
EDGER_PRESETS <- list(
  edger = list(
    variance_model = "quasi_likelihood",
    gene_filter = "supplied",
    collection_effect = TRUE,
    priors_learned_from = "supplied_genes"
  ),
  edger_improved = list(
    variance_model = "cell_embryo",
    gene_filter = "detectable_fold_change",
    collection_effect = TRUE,
    priors_learned_from = "all_genes"
  )
)


# Combinations that were scored in the planted benchmark on all three datasets. Any other
# combination runs, but its fit is marked validated = FALSE.
EDGER_VALIDATED_COMBINATIONS <- list(
  "edgeR" = EDGER_PRESETS$edger,
  "Improved edgeR" = EDGER_PRESETS$edger_improved,
  "supplied genes, embryo variance" = list(
    variance_model = "embryo",
    gene_filter = "supplied",
    collection_effect = TRUE,
    priors_learned_from = "supplied_genes"
  ),
  "supplied genes, embryo and cell variance" = list(
    variance_model = "cell_embryo",
    gene_filter = "supplied",
    collection_effect = TRUE,
    priors_learned_from = "supplied_genes"
  )
)


# Every fixed number of the method. None is tuned per dataset. They are stored with each fit.
EDGER_CONSTANTS <- list(

  # --- Gene filter (Methods step 5) ---

  # The fold change that must be detectable. Chosen before the benchmark was run.
  detectable_fold_change = 4,
  # Two-sided normal limit for p = 0.001: a change of exactly this many standard errors has an even
  # chance of reaching p <= 0.001.
  detectable_standard_errors = 3.29,
  # Genes are put in this many equal groups by total UMIs. Each group's median B and C enter the
  # filter, so that it does not depend on one gene's noisy estimate.
  filter_expression_groups = 10,

  # --- Grids on which the dispersions are evaluated (steps 2 and 3) ---

  # Values of C: 0.03 to 3,162.
  cell_dispersion_grid = 10^seq(-1.5, 3.5, by = 0.25),
  # Values of B at which its likelihood is computed. Each needs one fit per gene, so they are few.
  embryo_dispersion_computed = c(0.001, 0.01, 0.03, 0.06, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 8),
  # Finer grid, even in log B, to which that likelihood is carried by a natural cubic spline.
  embryo_dispersion_grid = exp(seq(log(0.001), log(8), length.out = 31)),
  # Cells of one embryo are put in at most this many groups of similar depth for the likelihood
  # terms that all cells share. It saves time; cells with UMIs always use their own depth.
  max_depth_groups_per_embryo = 20,

  # --- Learning the curve and the spread (steps 2 and 3) ---

  # Expression is standardized over genes and held within these limits, so that a few extreme genes
  # do not steer the curve.
  max_standardized_expression = 2.5,
  # Added to a gene's UMIs before the logarithm, so that few UMIs do not spread out too far.
  expression_pseudocount = 0.5,
  # The parameters of the prior are learned from at most this many genes, evenly spaced in expression.
  max_genes_to_learn_from = 1500,
  # With fewer supplied genes than this, the priors are learned from all genes instead, with a warning.
  min_supplied_genes_to_learn_from = 20,
  # Middle of the curve toward which the weak penalty pulls, and where the search starts.
  typical_cell_dispersion = 3,
  typical_embryo_dispersion = 0.02,
  # Spread (SD of the log dispersion) toward which the weak penalty pulls.
  typical_spread = 0.5,
  # Standard deviations of the weak penalties. They only keep the parameters away from extremes.
  penalty_sd_curve_middle = 4,
  penalty_sd_curve_shape = 2,
  penalty_sd_log_spread = 1,
  penalty_sd_collection_shift = 1,
  # Limits of the search. The upper limit of the curve's middle is the largest grid value.
  smallest_curve_middle = 1e-5,
  max_curve_slope = 3,
  max_curve_curvature = 2,
  spread_limits = c(0.1, 3),
  max_collection_shift = 3,
  # Limits and tolerances of nlminb(). The best of the searches is continued with the final tolerance.
  # The optimum is then known to 1e-5 or better in most fits, and to about 1e-4 where the likelihood is
  # flat; no more can be gained at the numerical precision.
  prior_search_max_iterations = 500,
  prior_search_max_evaluations = 1000,
  prior_search_tolerance = 1e-9,
  prior_search_step_tolerance = 1e-9,
  prior_search_final_tolerance = 1e-13,
  # A larger gradient than this at the end of the search gives a warning. Usual values are below 1e-3.
  prior_search_largest_gradient = 0.01,
  # The marginal likelihood can have several maxima. The search starts from each of these points and
  # keeps the best. middle_offset is added to the log of the typical dispersion.
  prior_search_starts = data.frame(
    middle_offset     = c(0.0, 0.0, 0.0, -1.5, 1.5, 3.0),
    gene_spread       = c(0.5, 1.5, 0.2,  0.4, 1.5, 0.5),
    collection_spread = c(0.5, 0.2, 1.5,  2.5, 1.0, 0.5)
  ),

  # --- Test (step 4) ---

  # A log variance is never treated as known better than this, and the degrees of freedom are never
  # larger than this. Beyond it the F distribution hardly changes.
  smallest_log_variance_uncertainty = 1e-4,
  max_degrees_of_freedom = 1e4,
  # A gene's total enters its expected counts as at least this many UMIs, so that none is zero.
  smallest_expected_gene_umis = 0.5,
  # Smallest difference between neighbouring grid values that an interpolation divides by.
  smallest_interpolation_difference = 1e-12,

  # --- Fit of the embryos' expected counts (steps 3 and 4) ---

  mean_fit_max_iterations = 200,
  mean_fit_max_halvings = 25,
  # A gene is finished when a step raises its log likelihood by less than this, and was predicted to
  # raise it by less than this (score times step) ...
  mean_fit_converged_gain = 1e-9,
  # ... and, for the likelihood of B, when that step is also shorter than this. The Cox-Reid term
  # changes in proportion to an error of the means; the likelihood itself only with its square.
  mean_fit_converged_step = 1e-8,
  # Rounding error allowed when checking that a step did not lower the log likelihood.
  mean_fit_rounding_error = 1e-12,
  # Longest step of one coefficient, on the natural log scale.
  mean_fit_max_step = 3,
  # A gene without UMIs in one group has no finite effect. Its likelihood is flat long before this.
  mean_fit_max_effect = 30,
  mean_fit_smallest_information = 1e-10,
  # Expression level at which a collection without UMIs starts; any small positive rate will do.
  mean_fit_smallest_starting_rate = 1e-12
)


# Probabilities and evidence are kept above this before a logarithm or a division.
EDGER_SMALLEST_PROBABILITY <- 1e-300


#' Settings that differ from the chosen method's preset
#'
#' Every argument left at NULL is taken from the preset of `method` in fit_edger().
#'
#' @param variance_model "quasi_likelihood", "embryo" or "cell_embryo".
#' @param gene_filter "supplied", "detectable_fold_change" or "none".
#' @param collection_effect TRUE or FALSE.
#' @param priors_learned_from "all_genes" or "supplied_genes".
#' @param detectable_fold_change Fold change of the gene filter (preset: 4).
#' @param detectable_standard_errors Standard errors of the gene filter (preset: 3.29).
#' @param keep_likelihoods TRUE to store each gene's likelihood of B and C over the grid in the fit.
#'   Needed only to redraw the evidence behind the learned curves. Makes the fit much larger.
#' @return An object of class "edger_settings", to be passed to fit_edger(). It holds only what was given.
#' @export
edger_settings <- function(variance_model = NULL, gene_filter = NULL, collection_effect = NULL,
                           priors_learned_from = NULL, detectable_fold_change = NULL,
                           detectable_standard_errors = NULL, keep_likelihoods = FALSE) {
  overrides <- list(
    variance_model = variance_model,
    gene_filter = gene_filter,
    collection_effect = collection_effect,
    priors_learned_from = priors_learned_from,
    detectable_fold_change = detectable_fold_change,
    detectable_standard_errors = detectable_standard_errors,
    keep_likelihoods = keep_likelihoods
  )
  structure(overrides[!vapply(overrides, is.null, logical(1))], class = "edger_settings")
}


#' All settings of a run: the method's preset, the overrides and the constants, checked
#'
#' @return A list: `method`, the four components, `keep_likelihoods`, `validated`, `validated_as`
#'   (name of the benchmarked combination, or NA) and `constants`.
#' @noRd
edger_resolve_settings <- function(method, overrides) {
  if (!is.character(method) || length(method) != 1 || !(method %in% names(EDGER_PRESETS))) {
    stop("method must be one of: ", paste(names(EDGER_PRESETS), collapse = ", "), ".", call. = FALSE)
  }
  if (!inherits(overrides, "edger_settings")) {
    stop("settings must come from edger_settings().", call. = FALSE)
  }
  components <- EDGER_PRESETS[[method]]
  for (name in intersect(names(components), names(overrides))) {
    components[[name]] <- overrides[[name]]
  }
  edger_check_components(components)

  constants <- EDGER_CONSTANTS
  for (name in c("detectable_fold_change", "detectable_standard_errors")) {
    if (!is.null(overrides[[name]])) {
      constants[[name]] <- overrides[[name]]
    }
  }
  edger_check_number(constants$detectable_fold_change, "detectable_fold_change", larger_than = 1)
  edger_check_number(constants$detectable_standard_errors, "detectable_standard_errors", larger_than = 0)
  # 4L and 4 are the same setting.
  constants$detectable_fold_change <- as.double(constants$detectable_fold_change)
  constants$detectable_standard_errors <- as.double(constants$detectable_standard_errors)
  if (!isTRUE(overrides$keep_likelihoods) && !isFALSE(overrides$keep_likelihoods)) {
    stop("keep_likelihoods must be TRUE or FALSE.", call. = FALSE)
  }

  is_same <- vapply(EDGER_VALIDATED_COMBINATIONS, identical, logical(1), components)
  validated <- any(is_same) && identical(constants, EDGER_CONSTANTS)
  c(
    list(method = method),
    components,
    list(
      keep_likelihoods = overrides$keep_likelihoods,
      validated = validated,
      validated_as = if (validated) names(which(is_same)) else NA_character_,
      constants = constants
    )
  )
}


#' Stop if a component has an unknown value or if two components do not fit together
#' @noRd
edger_check_components <- function(components) {
  for (name in names(EDGER_SETTING_CHOICES)) {
    value <- components[[name]]
    allowed <- EDGER_SETTING_CHOICES[[name]]
    if (length(value) != 1 || typeof(value) != typeof(allowed) || !(value %in% allowed)) {
      stop(name, " must be one of: ", paste(allowed, collapse = ", "), " (", typeof(allowed), "). Got: ",
           paste(format(value), collapse = ", "), " (", typeof(value), ").", call. = FALSE)
    }
  }
  uses_edger_test <- components$variance_model == "quasi_likelihood"

  if (uses_edger_test && components$gene_filter == "detectable_fold_change") {
    stop("gene_filter \"detectable_fold_change\" needs the variability between embryos and cells. ",
         "It cannot be combined with variance_model \"quasi_likelihood\".", call. = FALSE)
  }
  if (uses_edger_test &&
      (components$gene_filter == "supplied") != (components$priors_learned_from == "supplied_genes")) {
    stop("With variance_model \"quasi_likelihood\", edgeR learns its prior from exactly the genes it tests. ",
         "Use gene_filter \"supplied\" with priors_learned_from \"supplied_genes\", ",
         "or gene_filter \"none\" with \"all_genes\".", call. = FALSE)
  }
  if (!uses_edger_test && !components$collection_effect) {
    stop("variance_model \"", components$variance_model, "\" is defined within collections. ",
         "collection_effect must be TRUE.", call. = FALSE)
  }
  invisible(components)
}


#' Does this combination need the caller to supply genes?
#' @noRd
edger_needs_supplied_genes <- function(components) {
  components$gene_filter == "supplied" || components$priors_learned_from == "supplied_genes"
}


#' @noRd
edger_check_number <- function(value, name, larger_than) {
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) || value <= larger_than) {
    stop(name, " must be one number larger than ", larger_than, ".", call. = FALSE)
  }
}


#' Stop unless the benchmarked edgeR and limma are the ones in use
#'
#' packageVersion() reports a namespace that is already loaded before it searches the library
#' paths, so this checks the packages that the module will really call.
#' @noRd
edger_check_versions <- function() {
  found <- c(
    edgeR = as.character(utils::packageVersion("edgeR")),
    limma = as.character(utils::packageVersion("limma"))
  )
  if (!identical(found, EDGER_PINNED_VERSIONS)) {
    stop(sprintf("The edgeR tests need edgeR %s and limma %s. Found edgeR %s (%s) and limma %s (%s).",
                 EDGER_PINNED_VERSIONS[["edgeR"]], EDGER_PINNED_VERSIONS[["limma"]],
                 found[["edgeR"]], find.package("edgeR"),
                 found[["limma"]], find.package("limma")),
         call. = FALSE)
  }
  invisible(found)
}
