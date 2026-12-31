# Methods step 4. From the two dispersions to a p-value.


#' Expected counts if the knockout changed nothing
#'
#' Formula: mu_ig = S_i max(sum_i Y_ig, 0.5) / sum_i S_i, over the embryos of the test. Collections
#' are ignored here; the value only enters the variance of the effect.
#' @noRd
edger_expected_counts_without_change <- function(embryo_counts, embryos, constants) {
  gene_umis <- pmax(rowSums(embryo_counts), constants$smallest_expected_gene_umis)
  outer(gene_umis / sum(embryos$total_umis), embryos$total_umis)
}


#' Log of the variance of the estimated effect, for given dispersions
#'
#' Quantity: log v_g(B, C), with v_g the variance of beta_g (natural log fold change).
#'
#' Formula: the log rate of an embryo has variance about 1/mu_ig + B + C f_i. With the embryo weights
#' w_ig = 1 / (1/mu_ig + B + C f_i), and collections k combined by their information,
#'
#'   v_g = 1 / sum_k [ K_k O_k / (K_k + O_k) ],   K_k, O_k = sum of w_ig over knockout / control embryos.
#'
#' @param expected_counts mu_ig, genes x embryos.
#' @param embryos Rows of the embryo table for these embryos.
#' @param embryo_dispersion,cell_dispersion B and C, one per gene; one of them may be a single value.
#' @return One value per gene.
#' @noRd
edger_log_effect_variance <- function(expected_counts, embryos, embryo_dispersion, cell_dispersion) {
  weight <- 1 / (1 / expected_counts + edger_total_dispersion(embryo_dispersion, cell_dispersion, embryos))
  membership <- edger_collection_membership(embryos$collection)
  -log(edger_effect_information(
    knockout = weight %*% (membership * embryos$is_knockout),
    control = weight %*% (membership * !embryos$is_knockout)
  ))
}


#' How well the variance of the effect is known, as degrees of freedom
#'
#' Quantities: the mean M_g and variance U_g of log v_g over the posteriors, the degrees of freedom
#' nu_g, and the embryo dispersion that is put into the test.
#'
#' Formulas:
#'   M_g = E_B[ log v_g(B, C_g) ]
#'   U_g = Var_B[ log v_g(B, C_g) ] + Var_C[ log v_g(B_g, C) ]     B_g: posterior geometric mean
#'
#' A variance known through nu degrees of freedom, v = v_hat nu / chi^2_nu, has
#'   Var(log v) = trigamma(nu/2),   E(log v) = log v_hat + log(nu/2) - digamma(nu/2).
#' Matching both gives
#'   nu_g = 2 trigamma^-1(U_g),     log v_hat = M_g - log(nu_g/2) + digamma(nu_g/2),
#' and the dispersion for the test is the B at which log v_g(B, C_g) = log v_hat. It is a little
#' below the posterior geometric mean.
#'
#' Approximations: the uncertainties of B and C are added as if they were independent, and B is
#' interpolated linearly in log v between grid values and held within the grid. Without the cell
#' part, U_g has only its first term.
#'
#' @param embryo_posterior,cell_posterior Posteriors over the grids, genes x grid;
#'   `cell_posterior` is NULL if the cell part is off.
#' @return Data frame, one row per gene: `mean_log_variance` (M_g), `log_variance_uncertainty`
#'   (U_g), `degrees_of_freedom` (nu_g), `embryo_dispersion` (B for the test).
#' @noRd
edger_effect_variance_uncertainty <- function(expected_counts, embryos, embryo_posterior, cell_dispersion,
                                              cell_posterior, constants) {
  n_genes <- nrow(expected_counts)
  log_grid <- log(constants$embryo_dispersion_grid)
  log_variance_by_b <- matrix(vapply(
    constants$embryo_dispersion_grid,
    function(b) edger_log_effect_variance(expected_counts, embryos, b, cell_dispersion),
    numeric(n_genes)
  ), nrow = n_genes)
  mean_log_variance <- edger_posterior_mean(embryo_posterior, log_variance_by_b)
  uncertainty <- edger_posterior_variance(embryo_posterior, log_variance_by_b)

  if (!is.null(cell_posterior)) {
    typical_b <- exp(edger_posterior_mean(embryo_posterior, log_grid))
    log_variance_by_c <- matrix(vapply(
      constants$cell_dispersion_grid,
      function(c) edger_log_effect_variance(expected_counts, embryos, typical_b, c),
      numeric(n_genes)
    ), nrow = n_genes)
    uncertainty <- uncertainty + edger_posterior_variance(cell_posterior, log_variance_by_c)
  }

  degrees_of_freedom <- edger_degrees_of_freedom(uncertainty, constants)
  data.frame(
    mean_log_variance = mean_log_variance,
    log_variance_uncertainty = uncertainty,
    degrees_of_freedom = degrees_of_freedom,
    embryo_dispersion = edger_dispersion_for_test(mean_log_variance, degrees_of_freedom, log_variance_by_b,
                                                  log_grid, constants)
  )
}


#' Degrees of freedom from the uncertainty of a log variance: nu = 2 trigamma^-1(U)
#'
#' U is not taken below 1e-4 and nu not above 10,000.
#' @noRd
edger_degrees_of_freedom <- function(uncertainty, constants) {
  known_at_best <- pmax(uncertainty, constants$smallest_log_variance_uncertainty)
  pmin(2 * limma::trigammaInverse(known_at_best), constants$max_degrees_of_freedom)
}


#' The embryo dispersion that is put into the test
#'
#' Quantity: the B at which the variance of the effect equals its estimate v_hat, with
#'   log v_hat = M - log(nu / 2) + digamma(nu / 2).
#' The F distribution with nu degrees of freedom already allows for an uncertain variance, so the
#' variance itself is taken a little below exp(M).
#'
#' @param mean_log_variance,degrees_of_freedom M and nu, one per gene.
#' @param log_variance_by_b log v(B, C_g), genes x grid of B.
#' @noRd
edger_dispersion_for_test <- function(mean_log_variance, degrees_of_freedom, log_variance_by_b, log_grid, constants) {
  log_variance_estimate <- mean_log_variance - log(degrees_of_freedom / 2) + digamma(degrees_of_freedom / 2)
  exp(edger_interpolate_grid(log_variance_by_b, log_variance_estimate, log_grid,
                             constants$smallest_interpolation_difference))
}


#' Grid position at which each gene's increasing function reaches a target, by linear interpolation
#'
#' @param values Matrix, genes x grid, increasing along the grid.
#' @return One value per gene, held within the grid.
#' @noRd
edger_interpolate_grid <- function(values, target, grid, smallest_difference) {
  genes <- seq_len(nrow(values))
  left <- pmin(pmax(rowSums(values < target), 1), ncol(values) - 1)
  value_left <- values[cbind(genes, left)]
  value_right <- values[cbind(genes, left + 1)]
  fraction <- (target - value_left) / pmax(value_right - value_left, smallest_difference)
  fraction <- pmin(pmax(fraction, 0), 1)
  grid[left] + fraction * (grid[left + 1] - grid[left])
}


#' Likelihood ratio of the models with and without a knockout effect
#'
#' Formula: Lambda_g = 2 [max log L(gamma, beta) - max log L(gamma, beta = 0)], at the same dispersions.
#' Both models have one level gamma per collection. Rounding below zero is set to zero.
#'
#' @param dispersion phi_ig, genes x embryos.
#' @return A list, one value per gene: `effect` (beta, natural log), `likelihood_ratio`, `converged`.
#' @noRd
edger_likelihood_ratio <- function(embryo_counts, embryos, dispersion, constants) {
  fit <- function(with_effect) {
    edger_fit_embryo_means(embryo_counts, embryos$total_umis, embryos$collection, embryos$is_knockout,
                           dispersion, with_effect, constants)
  }
  without_effect <- fit(with_effect = FALSE)
  with_effect <- fit(with_effect = TRUE)
  list(
    effect = with_effect$effect,
    likelihood_ratio = pmax(2 * (with_effect$log_likelihood - without_effect$log_likelihood), 0),
    converged = with_effect$converged & without_effect$converged
  )
}


#' Test the knockout effect of every gene
#'
#' Quantities: the fold change beta_g, the likelihood ratio Lambda_g and the p-value.
#'
#' Formula: p_g = P(F(1, nu_g) >= Lambda_g), with Lambda_g from edger_likelihood_ratio() at the
#' dispersions phi_ig = B_g + C_g f_i, and nu_g and B_g from edger_effect_variance_uncertainty().
#'
#' Assumes that the sum of negative binomial cells is negative binomial with the same variance.
#'
#' If a fit does not converge, or the test statistic or p-value is not finite, `converged` is FALSE.
#' edger_make_results() then leaves the gene out of the tested genes, with a reason.
#'
#' @param embryo_counts Y_ig, genes x embryos of the test.
#' @param embryos Rows of the embryo table for these embryos.
#' @param embryo_posterior,cell_dispersion,cell_posterior See edger_effect_variance_uncertainty().
#' @return Data frame, one row per gene: `log2_fold_change`, `standard_error` (of the log2 fold change
#'   within collections, exp(M_g / 2) / log 2, predicted for no change), `test_statistic` (Lambda_g),
#'   `degrees_of_freedom` (nu_g), `p_value`, `embryo_dispersion` (used in the test),
#'   `log_variance_uncertainty` (U_g), `converged`.
#' @noRd
edger_test_knockout_effect <- function(embryo_counts, embryos, embryo_posterior, cell_dispersion,
                                       cell_posterior, constants) {
  expected_counts <- edger_expected_counts_without_change(embryo_counts, embryos, constants)
  variance <- edger_effect_variance_uncertainty(expected_counts, embryos, embryo_posterior, cell_dispersion,
                                                cell_posterior, constants)
  dispersion <- edger_total_dispersion(variance$embryo_dispersion, cell_dispersion, embryos)
  test <- edger_likelihood_ratio(embryo_counts, embryos, dispersion, constants)
  p_value <- stats::pf(test$likelihood_ratio, 1, variance$degrees_of_freedom, lower.tail = FALSE)

  data.frame(
    log2_fold_change = test$effect / log(2),
    standard_error = exp(variance$mean_log_variance / 2) / log(2),
    test_statistic = test$likelihood_ratio,
    degrees_of_freedom = variance$degrees_of_freedom,
    p_value = p_value,
    embryo_dispersion = variance$embryo_dispersion,
    log_variance_uncertainty = variance$log_variance_uncertainty,
    converged = test$converged & is.finite(test$likelihood_ratio) & is.finite(p_value)
  )
}
