# Original edgeR: the quasi-likelihood F test on embryo totals.


#' edgeR's quasi-likelihood test
#'
#' Quantity: the knockout effect on each gene, and its p-value.
#'
#' Model: Var(Y_ig) = sigma_g^2 (mu_ig + phi mu_ig^2). phi is one dispersion for the cell type;
#' sigma_g^2 is the gene's quasi-dispersion, moderated across the genes in the fit. Because of that
#' moderation a gene's p-value depends on which other genes are in `embryo_counts`.
#'
#' All estimation is edgeR's own: DGEList(lib.size = S_i), glmQLFit(robust = TRUE, legacy = FALSE),
#' glmQLFTest() on the knockout coefficient. Normalization factors stay 1.
#'
#' If estimation fails, edgeR's error is passed on.
#'
#' @param embryo_counts UMIs, genes x embryos. Every gene must have at least one UMI.
#' @param embryos Data frame from edger_summarize_embryos().
#' @param design Design matrix from edger_design_matrix(); the last column is the knockout effect.
#' @return A list:
#'   `table`  data frame, one row per gene: `log2_fold_change`, `test_statistic` (F),
#'            `degrees_of_freedom` (residual plus prior), `p_value`, `common_dispersion` (phi) and
#'            `quasi_dispersion` (moderated sigma_g^2)
#'   `prior`  edgeR's prior for sigma_g^2: `degrees_of_freedom` and `quasi_dispersion`
#' @noRd
edger_test_quasi_likelihood <- function(embryo_counts, embryos, design) {
  embryo_totals <- edgeR::DGEList(counts = embryo_counts, lib.size = embryos$total_umis)
  fit <- edgeR::glmQLFit(embryo_totals, design, robust = TRUE, legacy = FALSE)
  test <- edgeR::glmQLFTest(fit, coef = ncol(design))
  list(
    table = data.frame(
      log2_fold_change = test$table$logFC,
      test_statistic = test$table$F,
      degrees_of_freedom = test$df.total,
      p_value = test$table$PValue,
      common_dispersion = fit$dispersion,
      quasi_dispersion = fit$s2.post
    ),
    prior = list(degrees_of_freedom = fit$df.prior, quasi_dispersion = fit$s2.prior)
  )
}
