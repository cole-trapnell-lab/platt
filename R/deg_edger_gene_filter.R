# Methods step 5. Which genes have enough information to be tested.


#' Standard error that each gene's log fold change would have if nothing changed
#'
#' Quantity: SE_g, on the natural log scale.
#'
#' Formula, over the shared collections, with T_g the gene's UMIs, S_a the UMIs of group a (knockout
#' or control) and S their sum:
#'
#'   SE_g^2 = 1 / (T_g S_k / S) + 1 / (T_g S_c / S)
#'          + B~ sum_a [ sum_i S_i^2 / S_a^2 ] + C~ sum_a [ sum_ij s_ij^2 / S_a^2 ]
#'
#' The first two terms are counting noise. B~ and C~ are the medians of B and C among genes with
#' similar T_g (ten equal groups; genes with the same total stay together).
#'
#' This is not the `standard_error` of the results. That one belongs to the test: it is on the log2
#' scale, uses the gene's own B and C, and compares embryos within collections. This one is on the
#' natural log scale, uses the medians, and pools the shared collections. It uses the gene's total
#' UMIs, never how they divide between the groups.
#'
#' A gene without UMIs in these collections gets an infinite SE.
#'
#' @param embryo_counts UMIs, genes x embryos of the shared collections.
#' @param embryos Their rows of the embryo table.
#' @param embryo_dispersion,cell_dispersion B_g (used in the test) and C_g, one per gene.
#' @return One value per gene.
#' @noRd
edger_filter_standard_error <- function(embryo_counts, embryos, embryo_dispersion, cell_dispersion, constants) {
  gene_umis <- rowSums(embryo_counts)
  is_knockout <- embryos$is_knockout
  group_total <- c(sum(embryos$total_umis[is_knockout]), sum(embryos$total_umis[!is_knockout]))
  group_share <- group_total / sum(group_total)

  sum_over_groups <- function(per_embryo) {
    sum(per_embryo[is_knockout]) / group_total[1]^2 + sum(per_embryo[!is_knockout]) / group_total[2]^2
  }
  embryo_weight <- sum_over_groups(embryos$total_umis^2)
  cell_weight <- sum_over_groups(embryos$inverse_effective_cells * embryos$total_umis^2)

  n_groups <- constants$filter_expression_groups
  middle_rank <- rank(gene_umis, ties.method = "average") - 0.5
  expression_group <- pmin(n_groups, 1L + as.integer(n_groups * middle_rank / length(gene_umis)))
  median_in_group <- function(values) {
    medians <- tapply(values, expression_group, stats::median, na.rm = TRUE)
    as.numeric(medians[as.character(expression_group)])
  }

  variance <- 1 / (gene_umis * group_share[1]) + 1 / (gene_umis * group_share[2]) +
    median_in_group(embryo_dispersion) * embryo_weight +
    median_in_group(cell_dispersion) * cell_weight
  standard_error <- sqrt(variance)
  standard_error[!is.finite(standard_error)] <- Inf
  standard_error
}


#' Can the wanted fold change be detected?
#'
#' A gene is tested if log(4) is at least 3.29 standard errors. 3.29 is the two-sided normal limit
#' for p = 0.001, so a true fourfold change then has at least an even chance to reach p <= 0.001.
#'
#' @return A list: `smallest_detectable_fold_change`, exp(3.29 SE_g), and `eligible`.
#' @noRd
edger_filter_genes <- function(standard_error, constants) {
  largest_standard_error <- log(constants$detectable_fold_change) / constants$detectable_standard_errors
  list(
    smallest_detectable_fold_change = exp(constants$detectable_standard_errors * standard_error),
    eligible = standard_error <= largest_standard_error
  )
}
