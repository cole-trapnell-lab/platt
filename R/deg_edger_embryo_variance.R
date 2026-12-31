# Methods step 3. Variability between embryos: the embryo dispersion B_g.


#' Adjusted profile log likelihood of B, for a set of embryos
#'
#' Quantity: log L_g(B), up to a constant, at the 11 computed values of B.
#'
#' Formula: with phi_ig = B + C_g f_i, and X the design (one level per collection, and the knockout
#' effect if both groups are present),
#'
#'   log L_g(B) = max over gamma, beta of sum_i log NB(Y_ig; mu_ig, phi_ig) - 1/2 log det(X' W X),
#'   W_ii = mu_ig / (1 + phi_ig mu_ig).
#'
#' The second term (Cox-Reid) accounts for having fitted the levels and the effect. So B measures
#' the spread of embryos within collection and group. The determinant is the product of the
#' information about each collection level and of edger_effect_information().
#'
#' Requires that each collection, and each group that is present, has UMIs of every gene; the caller
#' takes care of it. If the fit of any gene does not converge, it stops: a wrong likelihood would
#' also change the prior and so every other gene.
#'
#' @param embryo_counts UMIs, genes x embryos.
#' @param embryos Rows of the embryo table for these columns.
#' @param cell_dispersion C_g, one per gene.
#' @return Matrix, genes x computed values of B.
#' @noRd
edger_adjusted_profile_log_likelihood <- function(embryo_counts, embryos, cell_dispersion, constants) {
  has_both_groups <- any(embryos$is_knockout) && !all(embryos$is_knockout)
  membership <- edger_collection_membership(embryos$collection)
  collection_index <- match(embryos$collection, colnames(membership))
  knockout <- as.numeric(embryos$is_knockout)
  has_umis <- which(embryo_counts > 0)
  values <- constants$embryo_dispersion_computed
  result <- matrix(0, nrow(embryo_counts), length(values))
  means <- NULL

  for (value in seq_along(values)) {
    dispersion <- edger_total_dispersion(values[value], cell_dispersion, embryos)
    # The means change little from one value of B to the next, so each fit starts from the last one.
    means <- edger_fit_embryo_means(embryo_counts, embryos$total_umis, embryos$collection, embryos$is_knockout,
                                    dispersion, with_effect = has_both_groups, constants = constants, start = means,
                                    longest_last_step = constants$mean_fit_converged_step)
    if (!all(means$converged)) {
      stop("The likelihood of the embryo dispersion did not converge for ", sum(!means$converged),
           " genes.", call. = FALSE)
    }

    # Terms of the likelihood that depend on the dispersion but not on the means.
    size <- 1 / dispersion
    dispersion_terms <- matrix(0, nrow(embryo_counts), ncol(embryo_counts))
    dispersion_terms[has_umis] <- lgamma(embryo_counts[has_umis] + size[has_umis]) - lgamma(size[has_umis]) +
      embryo_counts[has_umis] * log(dispersion[has_umis])

    # log det(X' W X), with the knockout effect split off from the collection levels.
    expected <- exp(matrix(log(embryos$total_umis), nrow(embryo_counts), ncol(embryo_counts), byrow = TRUE) +
                    means$collection_level[, collection_index, drop = FALSE] +
                    outer(means$effect, knockout))
    weight <- expected / (1 + dispersion * expected)
    log_determinant <- rowSums(log(weight %*% membership))
    if (has_both_groups) {
      effect_information <- edger_effect_information(weight %*% (membership * knockout),
                                                     weight %*% (membership * (1 - knockout)))
      log_determinant <- log_determinant + log(effect_information)
    }
    result[, value] <- means$log_likelihood + rowSums(dispersion_terms) - 0.5 * log_determinant
  }
  result
}


#' Likelihood of B in one group of embryos, on the fine grid
#'
#' Embryos of a collection or a group without any UMIs of the gene add only a constant to the
#' likelihood of B. They are left out for that gene. A gene that then has no residual degree of
#' freedom says nothing about B here, and its likelihood is flat (all ones).
#'
#' Approximation: the likelihood is computed at 11 values of B and carried to 31 by a natural cubic
#' spline in log B.
#'
#' @return Matrix, genes x grid values, each gene scaled to a maximum of 1; or NULL if these embryos
#'   leave no residual degree of freedom for any gene.
#' @noRd
edger_embryo_likelihood <- function(embryo_counts, embryos, cell_dispersion, constants) {
  if (edger_residual_df(embryos) < 1) {
    return(NULL)
  }
  membership <- edger_collection_membership(embryos$collection)
  collection_has_umis <- embryo_counts %*% membership > 0
  knockout_has_umis <- rowSums(embryo_counts[, embryos$is_knockout, drop = FALSE]) > 0
  control_has_umis <- rowSums(embryo_counts[, !embryos$is_knockout, drop = FALSE]) > 0

  # Genes that keep the same embryos are fitted together.
  pattern <- apply(cbind(collection_has_umis, knockout_has_umis, control_has_umis) * 1, 1, paste, collapse = "")
  log_likelihood <- matrix(0, nrow(embryo_counts), length(constants$embryo_dispersion_computed))
  for (genes in split(seq_len(nrow(embryo_counts)), pattern)) {
    example <- genes[1]
    group_has_umis <- ifelse(embryos$is_knockout, knockout_has_umis[example], control_has_umis[example])
    kept <- collection_has_umis[example, match(embryos$collection, colnames(membership))] & group_has_umis
    if (edger_residual_df(embryos[kept, ]) < 1) {
      next
    }
    log_likelihood[genes, ] <- edger_adjusted_profile_log_likelihood(
      embryo_counts[genes, kept, drop = FALSE], embryos[kept, ], cell_dispersion[genes], constants
    )
  }
  log_likelihood <- log_likelihood - log_likelihood[, 1]
  if (any(!is.finite(log_likelihood))) {
    stop("The likelihood of the embryo dispersion is not finite for ",
         sum(!is.finite(rowSums(log_likelihood))), " genes.", call. = FALSE)
  }
  to_fine_grid <- edger_spline_weights(log(constants$embryo_dispersion_computed), log(constants$embryo_dispersion_grid))
  edger_scale_likelihood(log_likelihood %*% t(to_fine_grid))
}


#' Matrix that carries values at `from` to a natural cubic spline at `to` (rows: to, columns: from)
#' @noRd
edger_spline_weights <- function(from, to) {
  vapply(
    seq_along(from),
    function(knot) stats::splinefun(from, as.numeric(seq_along(from) == knot), method = "natural")(to),
    numeric(length(to))
  )
}


#' Likelihoods of B, one matrix per set of embryos
#'
#' All shared collections together form the first set: B is needed there, for the test. Every other
#' collection is a set of its own, because its B may differ (see edger_learn_dispersion()).
#'
#' @param cell_dispersion C_g, one per gene (zeros if the cell part is off).
#' @return Named list of matrices, genes x grid values. The first, "shared_collections", is flat if
#'   the shared collections leave no residual degree of freedom.
#' @noRd
edger_embryo_likelihoods <- function(inputs, cell_dispersion, constants) {
  embryos <- inputs$embryos
  likelihood_of <- function(kept) {
    edger_embryo_likelihood(inputs$embryo_counts[, kept, drop = FALSE], embryos[kept, ], cell_dispersion, constants)
  }

  shared <- likelihood_of(embryos$in_shared_collection)
  if (is.null(shared)) {
    shared <- matrix(1, nrow(inputs$embryo_counts), length(constants$embryo_dispersion_grid))
  }
  other_collections <- unique(embryos$collection[!embryos$in_shared_collection])
  others <- lapply(other_collections, function(name) likelihood_of(embryos$collection == name))
  names(others) <- other_collections
  c(list(shared_collections = shared), others[!vapply(others, is.null, logical(1))])
}


#' Embryo dispersion of every gene
#'
#' Quantity: B_g, the squared coefficient of variation of a gene's expression between embryos of the
#' same collection and group.
#'
#' Formula: gene g has a general level u_g ~ N(m0 + m1 z_g + m2 z_g^2, tau^2). In EVERY set h of
#' embryos, the tested one included, its log dispersion varies around that level:
#'   log B_gh ~ N(u_g + c_h, tau_c^2),
#' with a shift c_h common to all genes, and c = 0 in the tested set. B_g is B_gh of the tested set. A
#' large tau_c means that other collections say little about it. Curve, spreads and shifts are learned
#' from the genes. The curve is a MEDIAN. The expected value lies above it by the factor
#' exp((tau^2 + tau_c^2) / 2), because the tested set varies around u_g as well. With a single set
#' there is no tau_c, and the factor is exp(tau^2 / 2).
#'
#' Assumes that B_g is the same in knockout and control embryos. C_g is held fixed at its estimate.
#'
#' @return See edger_learn_dispersion().
#' @noRd
edger_estimate_embryo_dispersion <- function(inputs, cell_dispersion, expression, constants) {
  edger_learn_dispersion(
    likelihoods = edger_embryo_likelihoods(inputs, cell_dispersion, constants),
    grid = constants$embryo_dispersion_grid,
    expression = expression,
    typical_dispersion = constants$typical_embryo_dispersion,
    constants = constants
  )
}
