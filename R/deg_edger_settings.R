# Settings, numerical constants and the version check.
#
# There is one method, edgeR on embryo totals. Each setting is named after the component it controls
# and can be switched by itself: which variability is modelled, which genes are tested, whether
# collections have their own level, and what the knockout effect may depend on.
# To add a component or a new choice, see "Extending" in dev/DEG_EDGER.md.


# Package versions the module was benchmarked with (Bioconductor 3.20). edgeR 4.2.2 gives different
# p-values on the same input, so any other version is refused.
EDGER_PINNED_VERSIONS <- c(edgeR = "4.4.2", limma = "3.62.2")


# What each setting may be.
EDGER_SETTING_CHOICES <- list(

  # Is variability between embryos (B_g) and between cells (C_g) estimated for each gene?
  # Both FALSE: original edgeR, one dispersion per cell type and a moderated quasi-dispersion.
  embryo_dispersion = c(TRUE, FALSE),
  cell_dispersion = c(TRUE, FALSE),

  # detectable_fold_change: genes for which a given fold change could be detected.
  # supplied:               the caller names the genes (for example the genes that pass a pipeline's gates).
  # none:                   every gene with UMIs.
  gene_filter = c("detectable_fold_change", "supplied", "none"),

  # TRUE: each collection has its own expression level, so embryos are compared within collections.
  collection_effect = c(TRUE, FALSE),

  # What the knockout effect may depend on.
  # shared: one effect for all collections and ages.
  knockout_effect = "shared",

  # Genes from which the priors (curve and spread) are learned.
  priors_learned_from = c("all_genes", "supplied_genes")
)


# Combinations that were scored in the planted benchmark on all three datasets. Any other
# combination runs, but its fit is marked validated = FALSE.
EDGER_VALIDATED_COMBINATIONS <- list(
  "default" = list(
    embryo_dispersion = TRUE,
    cell_dispersion = TRUE,
    gene_filter = "detectable_fold_change",
    collection_effect = TRUE,
    knockout_effect = "shared",
    priors_learned_from = "all_genes"
  ),
  "original edgeR, supplied genes" = list(
    embryo_dispersion = FALSE,
    cell_dispersion = FALSE,
    gene_filter = "supplied",
    collection_effect = TRUE,
    knockout_effect = "shared",
    priors_learned_from = "supplied_genes"
  ),
  "embryo variability, supplied genes" = list(
    embryo_dispersion = TRUE,
    cell_dispersion = FALSE,
    gene_filter = "supplied",
    collection_effect = TRUE,
    knockout_effect = "shared",
    priors_learned_from = "supplied_genes"
  ),
  "embryo and cell variability, supplied genes" = list(
    embryo_dispersion = TRUE,
    cell_dispersion = TRUE,
    gene_filter = "supplied",
    collection_effect = TRUE,
    knockout_effect = "shared",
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


#' Settings of fit_edger()
#'
#' The defaults are the benchmarked method. Switch single components to see what each one does:
#'
#' ```
#' edger_settings()                                                      # the default
#' edger_settings(cell_dispersion = FALSE)                              # embryo variability only
#' edger_settings(embryo_dispersion = FALSE, cell_dispersion = FALSE)  # original edgeR
#' ```
#'
#' @param embryo_dispersion TRUE to estimate each gene's variability between embryos.
#' @param cell_dispersion TRUE to estimate each gene's variability between cells. Needs
#'   `embryo_dispersion`: cells alone would hide the differences between embryos.
#' @param gene_filter Which genes are tested: "detectable_fold_change" (a given fold change could be
#'   detected), "supplied" (the genes given to fit_edger()) or "none". NULL: "detectable_fold_change",
#'   or "supplied" with original edgeR, which cannot predict what is detectable.
#' @param collection_effect TRUE to compare embryos within collections. FALSE only with original edgeR.
#' @param knockout_effect "shared": one effect for all collections and ages. The only choice so far.
#' @param priors_learned_from "all_genes" or "supplied_genes". NULL: the supplied genes if they are the
#'   ones tested, otherwise all genes.
#' @param detectable_fold_change Fold change of the gene filter.
#' @param detectable_standard_errors Standard errors of the gene filter.
#' @param keep_likelihoods TRUE to store each gene's likelihood of B and C over the grid in the fit.
#'   Needed only to redraw the evidence behind the learned curves. Makes the fit much larger.
#' @return An object of class "edger_settings", to be passed to fit_edger().
#' @export
edger_settings <- function(embryo_dispersion = TRUE, cell_dispersion = TRUE, gene_filter = NULL,
                           collection_effect = TRUE, knockout_effect = "shared", priors_learned_from = NULL,
                           detectable_fold_change = 4, detectable_standard_errors = 3.29,
                           keep_likelihoods = FALSE) {
  if (is.null(gene_filter)) {
    gene_filter <- if (isFALSE(embryo_dispersion)) "supplied" else "detectable_fold_change"
  }
  if (is.null(priors_learned_from)) {
    priors_learned_from <- if (identical(gene_filter, "supplied")) "supplied_genes" else "all_genes"
  }
  settings <- list(
    embryo_dispersion = embryo_dispersion,
    cell_dispersion = cell_dispersion,
    gene_filter = gene_filter,
    collection_effect = collection_effect,
    knockout_effect = knockout_effect,
    priors_learned_from = priors_learned_from,
    detectable_fold_change = detectable_fold_change,
    detectable_standard_errors = detectable_standard_errors,
    keep_likelihoods = keep_likelihoods
  )
  edger_check_components(settings)
  edger_check_number(detectable_fold_change, "detectable_fold_change", larger_than = 1)
  edger_check_number(detectable_standard_errors, "detectable_standard_errors", larger_than = 0)
  if (!isTRUE(keep_likelihoods) && !isFALSE(keep_likelihoods)) {
    stop("keep_likelihoods must be TRUE or FALSE.", call. = FALSE)
  }
  structure(settings, class = "edger_settings")
}


#' All settings of a run, with the constants
#'
#' @return A list: the components, `variance_model` (the name the code uses for the two kinds of
#'   variability together), `keep_likelihoods`, `validated`, `validated_as` (name of the benchmarked
#'   combination, or NA) and `constants`.
#' @noRd
edger_resolve_settings <- function(settings) {
  if (!inherits(settings, "edger_settings")) {
    stop("settings must come from edger_settings().", call. = FALSE)
  }
  components <- unclass(settings)[names(EDGER_SETTING_CHOICES)]
  edger_check_components(components)

  constants <- EDGER_CONSTANTS
  # 4L and 4 are the same setting.
  constants$detectable_fold_change <- as.double(settings$detectable_fold_change)
  constants$detectable_standard_errors <- as.double(settings$detectable_standard_errors)

  is_same <- vapply(EDGER_VALIDATED_COMBINATIONS, identical, logical(1), components)
  validated <- any(is_same) && identical(constants, EDGER_CONSTANTS)
  c(
    components,
    list(
      variance_model = edger_variance_model(components),
      keep_likelihoods = settings$keep_likelihoods,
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
  if (components$cell_dispersion && !components$embryo_dispersion) {
    stop("cell_dispersion needs embryo_dispersion: cells alone would hide the differences between embryos. ",
         "For original edgeR, set both to FALSE.", call. = FALSE)
  }
  uses_edger_test <- !components$embryo_dispersion

  if (uses_edger_test && components$gene_filter == "detectable_fold_change") {
    stop("gene_filter \"detectable_fold_change\" needs the variability between embryos and cells. ",
         "With original edgeR, use \"supplied\" or \"none\".", call. = FALSE)
  }
  if (uses_edger_test &&
      (components$gene_filter == "supplied") != (components$priors_learned_from == "supplied_genes")) {
    stop("Original edgeR learns its prior from exactly the genes it tests. ",
         "Use gene_filter \"supplied\" with priors_learned_from \"supplied_genes\", ",
         "or gene_filter \"none\" with \"all_genes\".", call. = FALSE)
  }
  if (!uses_edger_test && !components$collection_effect) {
    stop("The variability between embryos is defined within collections. collection_effect must be TRUE.",
         call. = FALSE)
  }
  invisible(components)
}


#' The two kinds of variability as one name, on which the code branches
#' @noRd
edger_variance_model <- function(components) {
  if (!components$embryo_dispersion) {
    "quasi_likelihood"
  } else if (!components$cell_dispersion) {
    "embryo"
  } else {
    "cell_embryo"
  }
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
