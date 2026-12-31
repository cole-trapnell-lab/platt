# Methods step 2. Variability between cells of the same embryo: the cell dispersion C_g.


#' Put the cells of each embryo in groups of similar depth
#'
#' An embryo with few cells keeps every cell as its own group.
#'
#' @param cell_total_umis s_ij, UMIs per cell.
#' @param embryo_of_cell Embryo index of each cell.
#' @return Data frame: `embryo`, `mean_total_umis`, `n_cells`.
#' @noRd
edger_group_cells_by_depth <- function(cell_total_umis, embryo_of_cell, max_groups) {
  groups_of_one_embryo <- function(embryo) {
    depth <- cell_total_umis[embryo_of_cell == embryo]
    if (length(depth) <= max_groups) {
      group <- seq_along(depth)
    } else {
      group <- cut(rank(depth, ties.method = "first"), max_groups, labels = FALSE)
    }
    data.frame(
      embryo = embryo,
      mean_total_umis = as.numeric(tapply(depth, group, mean)),
      n_cells = as.numeric(table(group))
    )
  }
  do.call(rbind, lapply(sort(unique(embryo_of_cell)), groups_of_one_embryo))
}


#' Log likelihood of the single-cell counts, for every value of C on the grid
#'
#' Quantity: log L_g(C), the evidence of gene g's own cells about C_g.
#'
#' Model: y_ijg ~ NB(mean m_ijg = s_ij lambda_ig, dispersion C). The embryo's rate is replaced by
#' its estimate lambda_ig = Y_ig / S_i. Each embryo is thus compared only with itself, and
#' differences between embryos cannot enter C_g.
#'
#' Formula, without terms that do not depend on C:
#'
#'   log L_g(C) = sum over all cells of          -(1/C) log(1 + C m)
#'              + sum over cells with UMIs of     lgamma(y + 1/C) - lgamma(1/C) + y log(C m / (1 + C m))
#'              - 1/2 sum over embryos of         log K_ig,      K_ig = sum_j m / (1 + C m)
#'
#' The last line is a Cox-Reid correction for having estimated one rate per embryo; K_ig is the
#' information about that rate.
#'
#' Approximation: the first line and K_ig use groups of cells of similar depth (at most 20 per
#' embryo) and the group's mean depth. The second line uses each cell's own depth. For nearly
#' all genes the error is small near the maximum of the likelihood (about 0.1 log units or less); for
#' a few genes in large cell types it can exceed 1.
#'
#' An embryo without UMIs of the gene has no rate to estimate and adds nothing. A gene whose UMIs
#' say nothing about C has a flat likelihood; that is not a failure.
#'
#' @param inputs From edger_prepare_inputs().
#' @return Matrix, genes x values of C.
#' @noRd
edger_cell_log_likelihood <- function(inputs, constants) {
  counts <- Matrix::drop0(inputs$cell_counts)
  n_genes <- nrow(counts)
  n_embryos <- nrow(inputs$embryos)
  embryo_rate <- sweep(inputs$embryo_counts, 2, inputs$embryos$total_umis, "/")
  depth_groups <- edger_group_cells_by_depth(inputs$cell_total_umis, inputs$embryo_of_cell,
                                             constants$max_depth_groups_per_embryo)

  # Each stored entry of the sparse matrix is one cell with UMIs of one gene.
  gene_of_entry <- counts@i + 1L
  cell_of_entry <- rep.int(seq_len(ncol(counts)), diff(counts@p))
  entry_count <- counts@x
  entry_mean <- inputs$cell_total_umis[cell_of_entry] *
    embryo_rate[cbind(gene_of_entry, inputs$embryo_of_cell[cell_of_entry])]

  log_likelihood_at <- function(dispersion) {
    all_cells_part <- numeric(n_genes)
    rate_information <- matrix(0, n_genes, n_embryos)
    for (group in seq_len(nrow(depth_groups))) {
      embryo <- depth_groups$embryo[group]
      n_cells <- depth_groups$n_cells[group]
      expected <- embryo_rate[, embryo] * depth_groups$mean_total_umis[group]
      all_cells_part <- all_cells_part - n_cells * log1p(dispersion * expected) / dispersion
      rate_information[, embryo] <- rate_information[, embryo] +
        n_cells * expected / (1 + dispersion * expected)
    }

    entry_term <- counts
    entry_term@x <- lgamma(entry_count + 1 / dispersion) - lgamma(1 / dispersion) +
      entry_count * (log(dispersion * entry_mean) - log1p(dispersion * entry_mean))
    cells_with_umis_part <- Matrix::rowSums(entry_term)

    log_information <- ifelse(rate_information > 0, log(pmax(rate_information, EDGER_SMALLEST_PROBABILITY)), 0)
    all_cells_part + cells_with_umis_part - 0.5 * rowSums(log_information)
  }

  log_likelihood <- vapply(constants$cell_dispersion_grid, log_likelihood_at, numeric(n_genes))
  matrix(log_likelihood, nrow = n_genes)
}


#' Cell dispersion of every gene: its own evidence combined with what is usual at its expression
#'
#' Quantity: C_g, the squared coefficient of variation of a gene's expression between cells of one
#' embryo.
#'
#' Formula: log C_g ~ N(m0 + m1 z_g + m2 z_g^2, tau^2), learned from the genes, multiplied by
#' L_g(C). The estimate is the posterior geometric mean, exp E[log C_g]. The curve exp(m0 + ...) is
#' the MEDIAN dispersion at an expression level, not its expected value, which is higher by the
#' factor exp(tau^2 / 2).
#'
#' Assumes one C_g per gene in the cell type: the same in every embryo, collection and group.
#'
#' If the search for the prior fails from every starting point, edger_learn_dispersion() stops.
#'
#' @param expression From edger_standardize_expression().
#' @return See edger_learn_dispersion().
#' @noRd
edger_estimate_cell_dispersion <- function(inputs, expression, constants) {
  log_likelihood <- edger_cell_log_likelihood(inputs, constants)
  edger_learn_dispersion(
    likelihoods = list(all_embryos = edger_scale_likelihood(log_likelihood)),
    grid = constants$cell_dispersion_grid,
    expression = expression,
    typical_dispersion = constants$typical_cell_dispersion,
    constants = constants
  )
}
