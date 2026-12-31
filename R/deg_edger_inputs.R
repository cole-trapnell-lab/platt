# Checks on the input, and the step from single cells to embryo totals.
#
# One call of the module is one cell type in one comparison: knockout embryos against control
# embryos.


#' Stop if the input is not what the module expects
#'
#' @param counts Sparse matrix (dgCMatrix), genes x cells, of UMI counts, with gene ids as row names
#'   and cell ids as column names.
#' @param metadata Data frame with one row per cell, in the order of the columns of `counts`:
#'   `cell`       cell id
#'   `embryo`     embryo id
#'   `group`      "knockout" or "control"
#'   `collection` collection (batch) of the embryo
#'   `total_umis` UMIs of the cell over ALL genes, not only the rows of `counts`
#' @noRd
edger_check_inputs <- function(counts, metadata) {
  if (!inherits(counts, "dgCMatrix")) {
    stop("counts must be a sparse matrix of class dgCMatrix (genes x cells).", call. = FALSE)
  }
  if (nrow(counts) == 0 || ncol(counts) == 0) {
    stop(sprintf("counts is empty: %d genes x %d cells.", nrow(counts), ncol(counts)), call. = FALSE)
  }
  edger_check_ids(rownames(counts), "gene", "row")
  edger_check_ids(colnames(counts), "cell", "column")
  if (any(!is.finite(counts@x)) || any(counts@x < 0) || any(counts@x != round(counts@x))) {
    stop("counts must hold UMI counts: whole numbers, zero or larger.", call. = FALSE)
  }
  needed_columns <- c("cell", "embryo", "group", "collection", "total_umis")
  if (!is.data.frame(metadata)) {
    stop("metadata must be a data frame with the columns ", paste(needed_columns, collapse = ", "), ".", call. = FALSE)
  }
  absent_columns <- setdiff(needed_columns, names(metadata))
  if (length(absent_columns) > 0) {
    stop("metadata lacks the columns: ", paste(absent_columns, collapse = ", "), ".", call. = FALSE)
  }
  if (!identical(as.character(metadata$cell), colnames(counts))) {
    stop("metadata$cell must equal the column names of counts, in the same order.", call. = FALSE)
  }
  for (column in needed_columns) {
    if (anyNA(metadata[[column]])) {
      stop("metadata$", column, " has missing values.", call. = FALSE)
    }
  }
  unknown_groups <- setdiff(unique(as.character(metadata$group)), c("knockout", "control"))
  if (length(unknown_groups) > 0) {
    stop("metadata$group must be \"knockout\" or \"control\". Got: ",
         paste(unknown_groups, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.numeric(metadata$total_umis) || any(!is.finite(metadata$total_umis)) || any(metadata$total_umis <= 0)) {
    stop("metadata$total_umis must be finite and larger than zero for every cell.", call. = FALSE)
  }
  if (any(Matrix::colSums(counts) > metadata$total_umis * (1 + 1e-9))) {
    stop("metadata$total_umis is smaller than the UMIs in counts for at least one cell. ",
         "It must be the cell's total over all genes.", call. = FALSE)
  }
  edger_check_one_value_per_embryo(metadata, "group", "both knockout and control cells")
  edger_check_one_value_per_embryo(metadata, "collection", "cells of more than one collection")
  invisible(NULL)
}


#' @noRd
edger_check_ids <- function(ids, what, where) {
  if (is.null(ids) || anyNA(ids) || any(ids == "")) {
    stop("counts must have a ", what, " id as the name of every ", where, ".", call. = FALSE)
  }
  if (anyDuplicated(ids) > 0) {
    stop("counts has duplicated ", what, " ids.", call. = FALSE)
  }
}


#' @noRd
edger_check_one_value_per_embryo <- function(metadata, column, problem) {
  pairs <- unique(data.frame(embryo = as.character(metadata$embryo), value = as.character(metadata[[column]])))
  mixed_embryos <- unique(pairs$embryo[duplicated(pairs$embryo)])
  if (length(mixed_embryos) > 0) {
    stop("Embryo with ", problem, ": ", paste(utils::head(mixed_embryos, 5), collapse = ", "), ".", call. = FALSE)
  }
}


#' @noRd
edger_check_supplied_genes <- function(supplied_genes, gene_ids, settings) {
  if (!edger_needs_supplied_genes(settings)) {
    if (!is.null(supplied_genes)) {
      stop("supplied_genes was given, but these settings do not use it.", call. = FALSE)
    }
    return(invisible(NULL))
  }
  if (!is.character(supplied_genes) || length(supplied_genes) == 0 || anyNA(supplied_genes)) {
    stop("These settings need supplied_genes: a character vector of gene ids.", call. = FALSE)
  }
  unknown_genes <- setdiff(supplied_genes, gene_ids)
  if (length(unknown_genes) > 0) {
    stop(length(unknown_genes), " supplied genes are not rows of counts, for example ",
         paste(utils::head(unknown_genes, 3), collapse = ", "), ".", call. = FALSE)
  }
  invisible(NULL)
}


#' One row per embryo: group, collection and totals
#'
#' Quantities (Methods step 1), with s_ij the UMI total of cell j of embryo i:
#'   total_umis                S_i = sum_j s_ij              the embryo's library size
#'   inverse_effective_cells   f_i = sum_j s_ij^2 / S_i^2    the share of C_g left in the embryo's total
#'   effective_cells           1 / f_i                       equals the number of cells if all are equally deep
#' No other normalization is made (no TMM: in sparse embryo totals it biases fold changes when the
#' groups differ in cells per embryo).
#'
#' `in_shared_collection` marks collections that hold both knockout and control embryos. Only these
#' say anything about the knockout effect; the others still inform B_g and C_g.
#'
#' @return Data frame, one row per embryo, in alphabetical order (the same in every locale).
#' @noRd
edger_summarize_embryos <- function(metadata) {
  embryo_names <- sort(unique(as.character(metadata$embryo)), method = "radix")
  embryo_of_cell <- factor(as.character(metadata$embryo), levels = embryo_names)
  first_cell <- match(embryo_names, as.character(metadata$embryo))

  total_umis <- as.numeric(tapply(metadata$total_umis, embryo_of_cell, sum))
  sum_of_squares <- as.numeric(tapply(metadata$total_umis^2, embryo_of_cell, sum))
  collection <- as.character(metadata$collection)[first_cell]
  is_knockout <- as.character(metadata$group)[first_cell] == "knockout"
  shared_collections <- intersect(collection[is_knockout], collection[!is_knockout])

  data.frame(
    embryo = embryo_names,
    collection = collection,
    is_knockout = is_knockout,
    in_shared_collection = collection %in% shared_collections,
    n_cells = as.integer(table(embryo_of_cell)),
    total_umis = total_umis,
    inverse_effective_cells = sum_of_squares / total_umis^2,
    effective_cells = total_umis^2 / sum_of_squares,
    stringsAsFactors = FALSE
  )
}


#' Dispersion of an embryo total: phi_ig = B_g + C_g f_i
#'
#' Quantity: with it, the variance of an embryo total is Var(Y_ig) = mu_ig + mu_ig^2 phi_ig.
#'
#' Cells of one embryo share the embryo's deviation (B_g) and add their own (C_g). In the total of
#' many cells the cells' own deviations average out, to the share f_i = sum s_ij^2 / S_i^2.
#'
#' There is no interaction term B_g C_g f_i. It would arise if cells differ more in embryos with
#' higher expression. Planted tests gave almost the same discoveries with it.
#'
#' @param embryo_dispersion,cell_dispersion B and C, each one value or one per gene. A single value
#'   holds for all genes. Any other mixture of lengths stops.
#' @param embryos Rows of the embryo table.
#' @return Matrix, genes x embryos.
#' @noRd
edger_total_dispersion <- function(embryo_dispersion, cell_dispersion, embryos) {
  n_genes <- max(length(embryo_dispersion), length(cell_dispersion))
  if (!all(c(length(embryo_dispersion), length(cell_dispersion)) %in% c(1, n_genes))) {
    stop("B and C must each have one value, or one per gene.", call. = FALSE)
  }
  embryo_dispersion + outer(rep_len(cell_dispersion, n_genes), embryos$inverse_effective_cells)
}


#' UMIs of each gene in each embryo: Y_ig = sum_j y_ijg
#'
#' @return Matrix, genes x embryos.
#' @noRd
edger_sum_by_embryo <- function(counts, embryo_of_cell, embryo_names) {
  cell_to_embryo <- Matrix::sparseMatrix(
    i = seq_along(embryo_of_cell),
    j = embryo_of_cell,
    x = 1,
    dims = c(length(embryo_of_cell), length(embryo_names))
  )
  embryo_counts <- as.matrix(counts %*% cell_to_embryo)
  dimnames(embryo_counts) <- list(rownames(counts), embryo_names)
  embryo_counts
}


#' Everything the statistics need, for one cell type in one comparison
#'
#' @return A list:
#'   `cell_counts`     sparse UMI counts, genes x cells
#'   `cell_total_umis` s_ij, one per cell
#'   `embryo_of_cell`  row of `embryos` for each cell
#'   `embryos`         see edger_summarize_embryos()
#'   `embryo_counts`   Y_ig, genes x embryos
#' @noRd
edger_prepare_inputs <- function(counts, metadata) {
  edger_check_inputs(counts, metadata)
  embryos <- edger_summarize_embryos(metadata)
  embryo_of_cell <- match(as.character(metadata$embryo), embryos$embryo)
  list(
    cell_counts = counts,
    cell_total_umis = as.numeric(metadata$total_umis),
    embryo_of_cell = embryo_of_cell,
    embryos = embryos,
    embryo_counts = edger_sum_by_embryo(counts, embryo_of_cell, embryos$embryo)
  )
}


#' The same inputs for some of the genes
#' @noRd
edger_keep_genes <- function(inputs, genes) {
  inputs$cell_counts <- inputs$cell_counts[genes, , drop = FALSE]
  inputs$embryo_counts <- inputs$embryo_counts[genes, , drop = FALSE]
  inputs
}


#' Residual degrees of freedom: embryos left over after fitting the expected counts
#'
#' Fitted are one level per collection and, if both groups are present, the knockout effect. Whenever
#' this function is used with both groups, at least one collection holds both, so the coefficients can
#' be told apart.
#' @noRd
edger_residual_df <- function(embryos) {
  has_both_groups <- any(embryos$is_knockout) && !all(embryos$is_knockout)
  nrow(embryos) - length(unique(embryos$collection)) - has_both_groups
}


#' Which embryo belongs to which collection
#'
#' @return Matrix of 0 and 1, embryos x collections, in the order in which the collections appear.
#'   `genes x embryos` matrix %*% this matrix adds up over the embryos of each collection.
#' @noRd
edger_collection_membership <- function(collection) {
  collections <- unique(collection)
  membership <- 1 * outer(collection, collections, `==`)
  colnames(membership) <- collections
  membership
}


#' Why a comparison cannot be tested, or NA if it can
#' @noRd
edger_reason_not_testable <- function(embryos, collection_effect) {
  if (!any(embryos$is_knockout) || all(embryos$is_knockout)) {
    return("no embryos in one of the groups")
  }
  if (collection_effect && !any(embryos$in_shared_collection)) {
    return("no collection holds both knockout and control embryos")
  }
  if (!collection_effect) {
    embryos$collection <- "all"
  }
  if (edger_residual_df(embryos) < 1) {
    return("too few embryos to estimate variability")
  }
  NA_character_
}


#' The embryos whose counts enter the likelihood ratio test
#'
#' Normally those of the shared collections. If they leave no residual degree of freedom (one
#' embryo per group in a single collection), all embryos are used. The added embryos still say
#' nothing about the effect, because their collections have levels of their own.
#'
#' @return Logical, one per embryo.
#' @noRd
edger_select_test_embryos <- function(embryos) {
  if (edger_residual_df(embryos[embryos$in_shared_collection, ]) < 1) {
    return(rep(TRUE, nrow(embryos)))
  }
  embryos$in_shared_collection
}


#' Design matrix: a level per collection (optional) and the knockout effect in the last column
#' @noRd
edger_design_matrix <- function(embryos, collection_effect) {
  knockout <- as.numeric(embryos$is_knockout)
  collection <- factor(embryos$collection, levels = sort(unique(embryos$collection), method = "radix"))
  if (collection_effect && nlevels(collection) > 1) {
    design <- stats::model.matrix(~ collection + knockout)
  } else {
    design <- stats::model.matrix(~ knockout)
  }
  rownames(design) <- embryos$embryo
  design
}
