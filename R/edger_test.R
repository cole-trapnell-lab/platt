# edgeR quasi-likelihood test for within-cell-type differential expression, optionally with collection batch as a
# fixed effect (edger_batch). Experimental: not used by the pipeline's default DEG test.
#
# Standard edgeR on per-embryo pseudobulks of one cell type: raw UMI sums per embryo, library size = the embryo's UMI
# total over all genes in that cell type, design ~ perturbed (or ~ batch + perturbed), glmQLFit(robust = TRUE,
# legacy = FALSE), glmQLFTest on the perturbation coefficient. Batch columns that are aliased are dropped by a pivoted
# QR; if the perturbation column itself is aliased (no control embryo shares a batch with a perturbed one) or no
# residual degrees of freedom remain, the cell type is not tested. edgeR's own methods are used unchanged.
# As in the 2026-12-16 evaluation code (batchterm/run_unit.R). The edgeR calls themselves are in
# edger_test_quasi_likelihood() (deg_edger_quasi_likelihood.R), which fit_edger() uses as well when both kinds of variability are off.

#' edgeR quasi-likelihood test, optionally with a collection batch term, for one cell type
#'
#' @param counts genes x embryos raw UMI sums (pseudobulks of one cell type); row names are gene ids. Pass the genes
#'   the pipeline tests in this cell type: edgeR's dispersion trend and its robust prior are fit across them.
#' @param lib_size each embryo's UMI total over all genes in this cell type.
#' @param perturbed TRUE for perturbed embryos, FALSE for control embryos.
#' @param batch collection batch of each embryo, or NULL for no batch term.
#' @return A data.frame with one row per gene of `counts`: id, log2fc (edgeR's logFC), p_value, and status ("tested",
#'   "no UMIs", or why the cell type was not tested). BH adjustment is left to the caller (within cell type).
#'   Attribute `design` gives the design's column names (NULL when not tested).
#' @keywords internal
edger_test <- function(counts, lib_size, perturbed, batch = NULL) {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("edger_test needs the edgeR package (Bioconductor)")
  edger_check_versions()
  Y <- as.matrix(counts)
  perturbed <- as.logical(perturbed)
  stopifnot(ncol(Y) == length(lib_size), ncol(Y) == length(perturbed), !anyNA(perturbed),
            all(is.finite(lib_size) & lib_size > 0), is.null(batch) || length(batch) == ncol(Y))
  ids <- rownames(Y); if (is.null(ids)) ids <- as.character(seq_len(nrow(Y)))
  if (anyDuplicated(ids)) stop("gene ids must be unique")
  rownames(Y) <- ids
  out <- data.frame(id = ids, log2fc = NA_real_, p_value = NA_real_, status = "no UMIs", stringsAsFactors = FALSE)
  attr(out, "design") <- NULL
  if (sum(perturbed) < 1 || sum(!perturbed) < 1) {
    out$status <- "no embryos in a group"
    return(out)
  }
  arm <- perturbed
  if (!is.null(batch)) {
    if (anyNA(batch)) stop("batch has missing values")
    eb <- factor(batch)
    Dm <- if (nlevels(eb) > 1) stats::model.matrix(~ eb + arm) else stats::model.matrix(~ arm)
  } else {
    Dm <- stats::model.matrix(~ arm)
  }
  q <- qr(Dm); kc <- sort(q$pivot[seq_len(q$rank)])
  if (!(ncol(Dm) %in% kc)) {
    out$status <- "perturbation aliased with batch"
    return(out)
  }
  if (nrow(Dm) <= length(kc)) {
    out$status <- "no residual degrees of freedom"
    return(out)
  }
  Dm <- Dm[, kc, drop = FALSE]
  k <- rowSums(Y) > 0
  if (!any(k)) return(out)
  tt <- edger_test_quasi_likelihood(Y[k, , drop = FALSE], data.frame(total_umis = lib_size), Dm)$table
  out$log2fc[k] <- tt$log2_fold_change; out$p_value[k] <- tt$p_value; out$status[k] <- "tested"
  attr(out, "design") <- colnames(Dm)
  out
}
