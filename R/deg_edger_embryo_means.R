# Expected counts of the embryo totals, for a given dispersion.
#
# Two parts of the method need this fit: the likelihood of the embryo dispersion (step 3) and the
# likelihood ratio test (step 4).
#
# edgeR's own fit is not used for them, because it can stop far from the maximum for sparse genes
# in embryos of unequal depth. The log likelihood is concave in the coefficients, so Newton steps
# that are halved until the likelihood no longer falls always lead to its one maximum.


#' Fit the expected count of every gene in every embryo
#'
#' Quantity: the expression level of each collection, gamma_gk, and the knockout effect beta_g.
#'
#' Model: Y_ig ~ NB(mu_ig, phi_ig), log mu_ig = log S_i + gamma_g,k(i) + beta_g a_i, with a_i = 1 for
#' a knockout embryo and phi_ig known.
#'
#' A collection without UMIs of a gene is left out for that gene: its likelihood is a constant.
#' A gene without UMIs in one of the groups has no finite beta_g. Its likelihood approaches a
#' maximum while beta_g grows, so the test statistic is well defined but the fold change is only
#' "very large"; beta_g is held within +-30 on the natural log scale.
#'
#' A gene is finished when a step neither raised its log likelihood nor was predicted to raise it. The
#' second condition is needed because a step could jump over the maximum to a point of equal height.
#'
#' A gene that does not converge keeps its last values and is marked in `converged`.
#'
#' @param embryo_counts UMIs Y_ig, genes x embryos.
#' @param total_umis,collection,is_knockout One value per embryo (S_i, k(i), a_i).
#' @param dispersion phi_ig, genes x embryos.
#' @param with_effect TRUE to fit beta_g, FALSE to hold it at zero.
#' @param start Result of an earlier fit to start from, or NULL.
#' @param longest_last_step A gene is only finished when its last step was shorter than this. Leave
#'   it at Inf for genes that may be absent in one group: their steps never become short.
#' @return A list: `collection_level` (gamma, genes x collections), `effect` (beta, natural log),
#'   `log_likelihood` (without terms that depend only on the dispersion), `converged`.
#' @noRd
edger_fit_embryo_means <- function(embryo_counts, total_umis, collection, is_knockout, dispersion, with_effect,
                                   constants, start = NULL, longest_last_step = Inf) {
  membership <- edger_collection_membership(collection)
  collection_index <- match(collection, colnames(membership))
  n_genes <- nrow(embryo_counts)
  collection_counts <- embryo_counts %*% membership
  data <- list(
    embryo_counts = embryo_counts,
    log_total_umis = matrix(log(total_umis), n_genes, ncol(embryo_counts), byrow = TRUE),
    dispersion = dispersion,
    knockout = as.numeric(is_knockout),
    collection_index = collection_index,
    membership = membership,
    used = 1 * (collection_counts > 0)[, collection_index, drop = FALSE]
  )

  if (is.null(start)) {
    collection_umis <- drop(total_umis %*% membership)
    collection_rate <- collection_counts / rep(collection_umis, each = n_genes)
    level <- log(pmax(collection_rate, constants$mean_fit_smallest_starting_rate))
    effect <- numeric(n_genes)
  } else {
    level <- start$collection_level
    effect <- start$effect
  }
  log_likelihood <- edger_embryo_log_likelihood(data, seq_len(n_genes), level, effect)
  converged <- rep(FALSE, n_genes)
  stuck <- rep(FALSE, n_genes)

  for (iteration in seq_len(constants$mean_fit_max_iterations)) {
    genes <- which(!converged & !stuck)
    if (length(genes) == 0) {
      break
    }
    current_level <- level[genes, , drop = FALSE]
    step <- edger_newton_step(data, genes, current_level, effect[genes], with_effect, constants)
    moved <- edger_take_rising_step(data, genes, current_level, effect[genes], step, log_likelihood[genes], constants)

    gain <- moved$log_likelihood - log_likelihood[genes]
    level[genes, ] <- moved$level
    effect[genes] <- moved$effect
    log_likelihood[genes] <- moved$log_likelihood
    stuck[genes] <- !moved$found
    step_length <- pmax(apply(abs(step$level), 1, max), abs(step$effect))
    converged[genes] <- moved$found & gain < constants$mean_fit_converged_gain &
      step$predicted_gain < constants$mean_fit_converged_gain & step_length < longest_last_step
  }
  list(collection_level = level, effect = effect, log_likelihood = log_likelihood, converged = converged)
}


#' log mu_ig = log S_i + gamma_g,k(i) + beta_g a_i, for some of the genes
#' @noRd
edger_log_expected_counts <- function(data, genes, level, effect) {
  data$log_total_umis[genes, , drop = FALSE] +
    level[, data$collection_index, drop = FALSE] +
    outer(effect, data$knockout)
}


#' Log likelihood of some genes: sum_i Y log mu - (Y + 1/phi) log(1 + phi mu)
#'
#' Terms that do not depend on the means are left out.
#' @noRd
edger_embryo_log_likelihood <- function(data, genes, level, effect) {
  log_mean <- edger_log_expected_counts(data, genes, level, effect)
  counts <- data$embryo_counts[genes, , drop = FALSE]
  dispersion <- data$dispersion[genes, , drop = FALSE]
  per_embryo <- counts * log_mean - (counts + 1 / dispersion) * log1p(dispersion * exp(log_mean))
  rowSums(data$used[genes, , drop = FALSE] * per_embryo)
}


#' One Newton step for gamma and beta
#'
#' With u = d logL / d log mu and w = -d^2 logL / d (log mu)^2, the step solves (X' W X) step = X' u.
#' The collection levels interact only with the effect, not with each other, so they are eliminated
#' first (Schur complement) and no matrix has to be inverted per gene. The information about beta
#' that is left is edger_effect_information().
#'
#' The step of beta ends at the limit of +-30 at most, and the levels are updated for the step that
#' beta really takes. Parameters and likelihood therefore always belong together.
#'
#' @return A list: the steps `level` (genes x collections) and `effect`, and `predicted_gain`, the
#'   score times the step, summed over the coefficients (the Newton decrement). It is twice the gain
#'   of a quadratic likelihood and is zero only at the maximum.
#' @noRd
edger_newton_step <- function(data, genes, level, effect, with_effect, constants) {
  counts <- data$embryo_counts[genes, , drop = FALSE]
  dispersion <- data$dispersion[genes, , drop = FALSE]
  used <- data$used[genes, , drop = FALSE]
  mean <- exp(edger_log_expected_counts(data, genes, level, effect))
  score <- used * (counts - mean) / (1 + dispersion * mean)
  weight <- used * mean * (1 + dispersion * counts) / (1 + dispersion * mean)^2

  smallest <- constants$mean_fit_smallest_information
  limit_step <- function(step) {
    pmin(pmax(step, -constants$mean_fit_max_step), constants$mean_fit_max_step)
  }
  level_score <- score %*% data$membership
  collection_information <- weight %*% data$membership
  level_information <- pmax(collection_information, smallest)
  if (!with_effect) {
    level_step <- limit_step(level_score / level_information)
    no_effect <- numeric(length(genes))
    return(list(level = level_step, effect = no_effect, predicted_gain = rowSums(level_score * level_step)))
  }

  knockout_information <- weight %*% (data$membership * data$knockout)
  control_information <- weight %*% (data$membership * (1 - data$knockout))
  effect_information <- pmax(edger_effect_information(knockout_information, control_information), smallest)

  effect_score <- drop(score %*% data$knockout)
  effect_step <- effect_score - rowSums(knockout_information * level_score / level_information)
  effect_step <- limit_step(effect_step / effect_information)
  max_effect <- constants$mean_fit_max_effect
  effect_step <- pmin(pmax(effect + effect_step, -max_effect), max_effect) - effect
  level_step <- limit_step((level_score - knockout_information * effect_step) / level_information)
  predicted_gain <- rowSums(level_score * level_step) + effect_score * effect_step
  list(level = level_step, effect = effect_step, predicted_gain = predicted_gain)
}


#' Information about the knockout effect, with a free level for every collection
#'
#' Formula: sum_k K_k O_k / (K_k + O_k), with K_k and O_k the sums of the embryo weights over the
#' knockout and the control embryos of collection k. A collection without one of the groups adds
#' nothing. It equals the Schur complement sum K - sum K^2 / (K + O), but without its loss of digits.
#'
#' @param knockout,control K and O, genes x collections.
#' @return One value per gene.
#' @noRd
edger_effect_information <- function(knockout, control) {
  rowSums(knockout * control / pmax(knockout + control, EDGER_SMALLEST_PROBABILITY))
}


#' Take a step, halved for each gene until its log likelihood does not fall
#'
#' @return A list: the new `level`, `effect` and `log_likelihood`, and `found`, which is FALSE for a
#'   gene for which even the shortest step lowered the likelihood. Such a gene stays where it was.
#' @noRd
edger_take_rising_step <- function(data, genes, level, effect, step, log_likelihood, constants) {
  fraction <- rep(1, length(genes))
  found <- rep(FALSE, length(genes))
  new_log_likelihood <- log_likelihood
  allowed_fall <- constants$mean_fit_rounding_error * (1 + abs(log_likelihood))

  for (halving in seq_len(constants$mean_fit_max_halvings)) {
    open <- which(!found)
    if (length(open) == 0) {
      break
    }
    trial <- edger_embryo_log_likelihood(
      data,
      genes[open],
      level[open, , drop = FALSE] + fraction[open] * step$level[open, , drop = FALSE],
      effect[open] + fraction[open] * step$effect[open]
    )
    accepted <- trial >= log_likelihood[open] - allowed_fall[open]
    new_log_likelihood[open[accepted]] <- trial[accepted]
    found[open[accepted]] <- TRUE
    fraction[open[!accepted]] <- fraction[open[!accepted]] / 2
  }
  fraction[!found] <- 0

  list(
    level = level + fraction * step$level,
    effect = effect + fraction * step$effect,
    log_likelihood = new_log_likelihood,
    found = found
  )
}
