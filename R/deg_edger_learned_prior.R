# Learning what is usual from all genes, and combining it with each gene's own evidence. Used for
# the cell dispersion (Methods step 2) and the embryo dispersion (step 3).
#
# Notation, with D for the dispersion (B or C) and x = log D on a grid:
#   u_g                 general level of gene g:  u_g ~ N(m0 + m1 z_g + m2 z_g^2, tau^2)
#   x_gh                level in set h of embryos: x_gh ~ N(u_g + c_h, tau_c^2), with c = 0 in the first set
#   L_gh(x)             likelihood of set h
# "Set" 1 is the set that is tested; it varies around u_g like every other set. The estimate for the
# test is that of set 1. With a single set (always so for C), x_g = u_g, and tau_c and the shifts do
# not exist.


#' Scale log likelihoods so that each gene's largest likelihood is 1
#' @noRd
edger_scale_likelihood <- function(log_likelihood) {
  likelihood <- exp(log_likelihood - apply(log_likelihood, 1, max))
  likelihood[!is.finite(likelihood)] <- 0
  likelihood
}


#' Standardized expression z_g
#'
#' Formula: see edger_expression_score(). Center and scale are the mean and SD of log(UMIs + 0.5)
#' over the genes that the prior is learned from.
#'
#' @param gene_umis_all_embryos UMIs of each gene over all embryos, named by gene id.
#' @param learn_from Logical, the genes that the prior is learned from.
#' @return A list: `z`, `center`, `scale`, `learn_from`, `gene_id`.
#' @noRd
edger_standardize_expression <- function(gene_umis_all_embryos, learn_from, constants) {
  log_umis <- log(gene_umis_all_embryos[learn_from] + constants$expression_pseudocount)
  center <- mean(log_umis)
  scale <- stats::sd(log_umis)
  list(
    z = edger_expression_score(unname(gene_umis_all_embryos), center, scale, constants),
    center = center,
    scale = scale,
    learn_from = learn_from,
    gene_id = names(gene_umis_all_embryos)
  )
}


#' z = [log(UMIs + 0.5) - center] / scale, held within +-2.5
#'
#' If the scale is zero or unknown (all genes have the same total, or there is one gene), z is 0.
#' @noRd
edger_expression_score <- function(gene_umis_all_embryos, center, scale, constants) {
  z <- (log(gene_umis_all_embryos + constants$expression_pseudocount) - center) / scale
  z[!is.finite(z)] <- 0
  limit <- constants$max_standardized_expression
  pmin(pmax(z, -limit), limit)
}


#' Learn curve, spread and collection shifts, and return each gene's posterior
#'
#' The parameters maximize the marginal likelihood of the genes minus weak penalties:
#'
#'   sum_g log sum_u P(u | z_g) prod_h [ sum_x P_h(x | u) L_gh(x) ] - penalty
#'
#' The posterior of x_g in the first set of embryos is
#'
#'   p_g(x) ~ L_g1(x) sum_u P_1(x | u) P(u | z_g) prod_{h > 1} [ sum_x' P_h(x' | u) L_gh(x') ]
#'
#' Approximations: probabilities are sums over the grid, and the parameters are learned from at most
#' 1,500 genes, evenly spaced in expression. Every gene then gets its posterior.
#'
#' Stops if the search fails from every starting point, or if a gene's posterior has no mass.
#'
#' @param likelihoods List of matrices, genes x grid, from edger_scale_likelihood().
#' @param grid Values of the dispersion.
#' @param expression From edger_standardize_expression().
#' @param typical_dispersion Where the search starts and the penalty pulls the middle of the curve.
#' @return A list:
#'   `posterior`  matrix, genes x grid; every row sums to 1
#'   `prior`      the learned parameters (edger_describe_prior())
#'   `search`     how the search went (edger_search_prior())
#'   `curve`      exp(m0 + m1 z_g + m2 z_g^2): the median dispersion at the gene's expression
#'   `likelihoods` as given
#' @noRd
edger_learn_dispersion <- function(likelihoods, grid, expression, typical_dispersion, constants) {
  log_grid <- log(grid)
  genes <- edger_choose_learning_genes(expression, constants$max_genes_to_learn_from)
  parameter_table <- edger_prior_parameter_table(log(typical_dispersion), max(log_grid),
                                                 n_other_sets = length(likelihoods) - 1, constants)
  search <- edger_search_prior(
    likelihoods = lapply(likelihoods, function(likelihood) likelihood[genes, , drop = FALSE]),
    z = expression$z[genes],
    log_grid = log_grid,
    parameter_table = parameter_table,
    starts = edger_prior_starts(parameter_table, constants$prior_search_starts),
    constants = constants
  )
  list(
    posterior = edger_dispersion_posterior(likelihoods, expression$z, log_grid, search$estimate),
    prior = edger_describe_prior(search$estimate, names(likelihoods), expression),
    search = c(search, list(n_genes = length(genes), parameter_table = parameter_table)),
    curve = exp(edger_curve_height(expression$z, search$estimate)),
    likelihoods = likelihoods
  )
}


#' At most `max_genes` of the genes to learn from, evenly spaced in expression
#'
#' Genes with equal expression are put in the order of their ids, so the choice does not depend on
#' the order of the rows. Rows sorted by gene id give the order of the benchmarked code.
#' @noRd
edger_choose_learning_genes <- function(expression, max_genes) {
  genes <- which(expression$learn_from)
  if (length(genes) <= max_genes) {
    return(genes)
  }
  ordered_genes <- genes[order(expression$z[genes], expression$gene_id[genes], method = "radix")]
  ordered_genes[round(seq(1, length(genes), length.out = max_genes))]
}


#' The parameters to be learned, with their penalty and limits
#'
#' Penalty of a parameter p: (p - penalty_center)^2 / (2 penalty_sd^2). Spreads are learned as logs.
#'
#' @return Data frame with one row per parameter: m0, m1, m2, log_tau and, if there are other
#'   collections, log_tau_collection and one shift_ per collection.
#' @noRd
edger_prior_parameter_table <- function(log_typical, max_log_dispersion, n_other_sets, constants) {
  log_spread <- log(constants$typical_spread)
  log_spread_limits <- log(constants$spread_limits)
  curve <- data.frame(
    name = c("m0", "m1", "m2"),
    penalty_center = c(log_typical, 0, 0),
    penalty_sd = c(constants$penalty_sd_curve_middle, rep(constants$penalty_sd_curve_shape, 2)),
    lower = c(log(constants$smallest_curve_middle), -constants$max_curve_slope, -constants$max_curve_curvature),
    upper = c(max_log_dispersion, constants$max_curve_slope, constants$max_curve_curvature)
  )
  spread <- data.frame(
    name = c("log_tau", if (n_other_sets > 0) "log_tau_collection"),
    penalty_center = log_spread,
    penalty_sd = constants$penalty_sd_log_spread,
    lower = log_spread_limits[1],
    upper = log_spread_limits[2]
  )
  shifts <- NULL
  if (n_other_sets > 0) {
    shifts <- data.frame(
      name = paste0("shift_", seq_len(n_other_sets)),
      penalty_center = 0,
      penalty_sd = constants$penalty_sd_collection_shift,
      lower = -constants$max_collection_shift,
      upper = constants$max_collection_shift
    )
  }
  rbind(curve, spread, shifts)
}


#' Starting points of the search, one list element each, held within the limits
#' @noRd
edger_prior_starts <- function(parameter_table, starts) {
  lapply(seq_len(nrow(starts)), function(k) {
    point <- stats::setNames(parameter_table$penalty_center, parameter_table$name)
    point["m0"] <- point["m0"] + starts$middle_offset[k]
    point["log_tau"] <- log(starts$gene_spread[k])
    if ("log_tau_collection" %in% names(point)) {
      point["log_tau_collection"] <- log(starts$collection_spread[k])
    }
    pmin(pmax(point, parameter_table$lower), parameter_table$upper)
  })
}


#' Find the parameters: search from every start, then polish the best
#'
#' Uses nlminb() with the exact gradient. Its convergence code is stored but not used: it often says
#' "false convergence" when no further gain is possible at the numerical precision. The gradient is
#' the better check: a gradient above 0.01 gives a warning.
#'
#' @return A list: `estimate` (named), `objective`, `objective_by_start` (a large spread between
#'   starts means several maxima), `largest_gradient` (over parameters not at a limit; close to zero
#'   at a maximum; zero if all are at a limit), `at_limit` (names), `optimizer_code` and
#'   `optimizer_message`.
#' @noRd
edger_search_prior <- function(likelihoods, z, log_grid, parameter_table, starts, constants) {
  objective <- edger_prior_objective(likelihoods, z, log_grid, parameter_table)
  search_from <- function(point, tolerance) {
    stats::nlminb(point, objective$value, objective$gradient,
                  lower = parameter_table$lower, upper = parameter_table$upper,
                  control = list(iter.max = constants$prior_search_max_iterations,
                                 eval.max = constants$prior_search_max_evaluations,
                                 rel.tol = tolerance,
                                 x.tol = constants$prior_search_step_tolerance))
  }
  results <- lapply(starts, search_from, tolerance = constants$prior_search_tolerance)
  objective_by_start <- vapply(results, function(result) result$objective, numeric(1))
  if (!any(is.finite(objective_by_start))) {
    stop("The search for the prior failed from every starting point.", call. = FALSE)
  }
  best <- results[[which.min(objective_by_start)]]
  best <- edger_better_search(best, search_from(best$par, constants$prior_search_final_tolerance))

  estimate <- stats::setNames(best$par, parameter_table$name)
  free <- estimate > parameter_table$lower & estimate < parameter_table$upper
  largest_gradient <- max(0, abs(objective$gradient(estimate)[free]))
  if (!is.finite(largest_gradient) || largest_gradient > constants$prior_search_largest_gradient) {
    warning("The search for the prior may have stopped before the maximum: its largest gradient is ",
            signif(largest_gradient, 3), ".", call. = FALSE)
  }
  list(
    estimate = estimate,
    objective = best$objective,
    objective_by_start = objective_by_start,
    largest_gradient = largest_gradient,
    at_limit = parameter_table$name[!free],
    optimizer_code = best$convergence,
    optimizer_message = best$message
  )
}


#' The polished result of a search, or the result before it if the polish failed or made it worse
#' @noRd
edger_better_search <- function(before, polished) {
  if (is.finite(polished$objective) && polished$objective <= before$objective) polished else before
}


#' The function to minimize, minus the penalized log marginal likelihood, and its gradient
#'
#' Both come from the same calculation. The optimizer asks for them one after the other at the same
#' point, so the last result is remembered.
#' @noRd
edger_prior_objective <- function(likelihoods, z, log_grid, parameter_table) {
  last <- NULL
  at <- function(point) {
    if (is.null(last) || !identical(last$point, point)) {
      prior_parameters <- stats::setNames(point, parameter_table$name)
      last <<- c(list(point = point), edger_log_marginal_likelihood(likelihoods, z, log_grid, prior_parameters))
    }
    last
  }
  penalty_weight <- 1 / parameter_table$penalty_sd^2
  distance <- function(point) as.numeric(point) - parameter_table$penalty_center
  list(
    value = function(point) -at(point)$value + sum(penalty_weight * distance(point)^2) / 2,
    gradient = function(point) -at(point)$gradient + penalty_weight * distance(point)
  )
}


#' Log marginal likelihood of all genes, and its gradient in the parameters
#'
#' value = sum_g log sum_u P(u | z_g) prod_h A_gh(u), with A_gh(u) from edger_evidence_by_set().
#' With one set of embryos, A_g(u) = L_g(u).
#' @noRd
edger_log_marginal_likelihood <- function(likelihoods, z, log_grid, prior_parameters) {
  level <- edger_normal_on_grid(edger_curve_height(z, prior_parameters), exp(prior_parameters[["log_tau"]]), log_grid)
  n_sets <- length(likelihoods)

  if (n_sets == 1) {
    evidence <- likelihoods[[1]]
  } else {
    kernels <- edger_set_kernels(exp(prior_parameters[["log_tau_collection"]]),
                                 edger_collection_shifts(prior_parameters), log_grid)
    evidence_by_set <- lapply(edger_evidence_by_set(likelihoods, kernels), pmax, EDGER_SMALLEST_PROBABILITY)
    evidence <- Reduce(`*`, evidence_by_set)
  }
  joint <- level$probability * evidence
  gene_evidence <- pmax(rowSums(joint), EDGER_SMALLEST_PROBABILITY)

  # Derivative of each gene's log evidence in the height of the curve; then the chain rule.
  by_height <- rowSums(level$by_mean * evidence) / gene_evidence
  gradient <- c(
    m0 = sum(by_height),
    m1 = sum(by_height * z),
    m2 = sum(by_height * z^2),
    log_tau = sum(rowSums(level$by_log_sd * evidence) / gene_evidence)
  )
  if (n_sets > 1) {
    without_set <- lapply(evidence_by_set, function(own_evidence) joint / own_evidence / gene_evidence)
    derivative_of_set <- function(h, which_derivative) {
      sum(without_set[[h]] * (likelihoods[[h]] %*% t(kernels[[h]][[which_derivative]])))
    }
    by_spread <- vapply(seq_len(n_sets), derivative_of_set, numeric(1), which_derivative = "by_log_sd")
    by_shift <- vapply(seq_len(n_sets)[-1], derivative_of_set, numeric(1), which_derivative = "by_mean")
    gradient <- c(gradient, log_tau_collection = sum(by_spread), by_shift)
  }
  list(value = sum(log(gene_evidence)), gradient = as.numeric(gradient))
}


#' P_h(x | u) for every set h of embryos: x ~ N(u + c_h, tau_c^2)
#'
#' @param spread tau_c.
#' @param shifts c_h, one per set; the first is 0.
#' @return List with one result of edger_normal_on_grid() per set; rows are u, columns are x.
#' @noRd
edger_set_kernels <- function(spread, shifts, log_grid) {
  lapply(shifts, function(shift) edger_normal_on_grid(log_grid + shift, spread, log_grid))
}


#' Evidence of every set for the general level u of each gene: A_gh(u) = sum_x P_h(x | u) L_gh(x)
#'
#' @return List of matrices, genes x grid.
#' @noRd
edger_evidence_by_set <- function(likelihoods, kernels) {
  Map(function(likelihood, kernel) likelihood %*% t(kernel$probability), likelihoods, kernels)
}


#' Height of the learned curve in log D: m0 + m1 z + m2 z^2
#' @noRd
edger_curve_height <- function(z, prior_parameters) {
  prior_parameters[["m0"]] + prior_parameters[["m1"]] * z + prior_parameters[["m2"]] * z^2
}


#' Shifts c_h of all sets of embryos; the first set, the one that is tested, has none
#' @noRd
edger_collection_shifts <- function(prior_parameters) {
  c(0, unname(prior_parameters[grepl("^shift_", names(prior_parameters))]))
}


#' Probability of each grid value under N(mean, sd^2), with derivatives
#'
#' A grid value stands for the interval that is closest to it; the two end values take the tails.
#'
#' An interval above the mean is a difference of upper tails, one below it a difference of lower
#' tails. The usual lower tail alone would round to 1 beyond 8.3 SD and lose the right side.
#'
#' @param mean One value per row.
#' @return A list of matrices, length(mean) x length(log_grid): `probability`, and its derivatives
#'   `by_mean` and `by_log_sd`.
#' @noRd
edger_normal_on_grid <- function(mean, sd, log_grid) {
  midpoints <- (log_grid[-1] + log_grid[-length(log_grid)]) / 2
  standardized <- outer(-mean, midpoints, `+`) / sd
  lower_tail <- stats::pnorm(standardized)
  upper_tail <- stats::pnorm(standardized, lower.tail = FALSE)
  from_lower_tails <- cbind(lower_tail, 1) - cbind(0, lower_tail)
  from_upper_tails <- cbind(1, upper_tail) - cbind(upper_tail, 0)
  starts_above_mean <- cbind(FALSE, standardized > 0)

  density <- stats::dnorm(standardized)
  difference <- function(at_midpoints) cbind(at_midpoints, 0) - cbind(0, at_midpoints)
  list(
    probability = unname(ifelse(starts_above_mean, from_upper_tails, from_lower_tails)),
    by_mean = unname(difference(-density / sd)),
    by_log_sd = unname(difference(-density * standardized))
  )
}


#' Posterior of log D in the first set of embryos (formula in edger_learn_dispersion())
#'
#' Stops if a gene has no probability anywhere: its likelihood and the learned curve then lie so far
#' apart that their product is below the smallest number the computer can hold.
#'
#' @return Matrix, genes x grid; every row sums to 1.
#' @noRd
edger_dispersion_posterior <- function(likelihoods, z, log_grid, prior_parameters) {
  height <- edger_curve_height(z, prior_parameters)
  level <- edger_normal_on_grid(height, exp(prior_parameters[["log_tau"]]), log_grid)$probability
  if (length(likelihoods) > 1) {
    kernels <- edger_set_kernels(exp(prior_parameters[["log_tau_collection"]]),
                                 edger_collection_shifts(prior_parameters), log_grid)
    evidence_of_other_sets <- Reduce(`*`, edger_evidence_by_set(likelihoods[-1], kernels[-1]))
    level <- (level * evidence_of_other_sets) %*% kernels[[1]]$probability
  }
  posterior <- level * likelihoods[[1]]
  mass <- rowSums(posterior)
  without_mass <- !is.finite(mass) | mass <= 0
  if (any(without_mass)) {
    stop("The posterior of the dispersion has no mass for ", sum(without_mass), " genes (first: row ",
         which(without_mass)[1], "). Their likelihood and the learned curve do not overlap.", call. = FALSE)
  }
  posterior / mass
}


#' The learned parameters in readable form
#'
#' @return A list: `curve` (m0, m1, m2, natural log), `spread_between_genes` (tau),
#'   `spread_between_collections` (tau_c, or NA), `collection_shifts` (c_h, named by collection),
#'   and `expression_center` and `expression_scale`, which turn UMI totals into z.
#' @noRd
edger_describe_prior <- function(prior_parameters, set_names, expression) {
  has_other_sets <- length(set_names) > 1
  list(
    curve = prior_parameters[c("m0", "m1", "m2")],
    spread_between_genes = exp(prior_parameters[["log_tau"]]),
    spread_between_collections = if (has_other_sets) exp(prior_parameters[["log_tau_collection"]]) else NA_real_,
    collection_shifts = if (has_other_sets) {
      stats::setNames(edger_collection_shifts(prior_parameters)[-1], set_names[-1])
    } else {
      numeric(0)
    },
    expression_center = expression$center,
    expression_scale = expression$scale
  )
}


#' Mean of a function of the dispersion under each gene's posterior
#'
#' @param values Vector over the grid, or matrix genes x grid.
#' @noRd
edger_posterior_mean <- function(posterior, values) {
  if (is.matrix(values)) {
    return(rowSums(posterior * values))
  }
  drop(posterior %*% values)
}


#' Variance of a function of the dispersion under each gene's posterior
#' @noRd
edger_posterior_variance <- function(posterior, values) {
  pmax(edger_posterior_mean(posterior, values^2) - edger_posterior_mean(posterior, values)^2, 0)
}


#' Grid value at which each gene's posterior reaches a given probability
#' @noRd
edger_posterior_quantile <- function(posterior, grid, probability) {
  cumulative <- t(apply(posterior, 1, cumsum))
  grid[max.col(cumulative >= probability, ties.method = "first")]
}


#' Estimate and uncertainty of the dispersion of every gene
#'
#' @return Data frame: `gene_id`, `estimate` (posterior geometric mean, exp E[log D]), `log_sd`
#'   (posterior SD of the natural log), `lower_90` and `upper_90` (5% and 95% points, on the grid)
#'   and `curve` (learned median at the gene's expression).
#' @noRd
edger_summarize_dispersion <- function(gene_ids, learned, grid) {
  log_grid <- log(grid)
  data.frame(
    gene_id = gene_ids,
    estimate = exp(edger_posterior_mean(learned$posterior, log_grid)),
    log_sd = sqrt(edger_posterior_variance(learned$posterior, log_grid)),
    lower_90 = edger_posterior_quantile(learned$posterior, grid, 0.05),
    upper_90 = edger_posterior_quantile(learned$posterior, grid, 0.95),
    curve = learned$curve,
    stringsAsFactors = FALSE
  )
}
