#' This function takes a numeric vector `p` and returns a probability vector
#' where each element is divided by the sum of all elements in `p`. If the sum
#' of `p` is zero, the function returns a vector of zeros.
#'
#' @param p A numeric vector.
#'
#' @return A numeric vector of probabilities.
#'
#' @examples
#' makeprobsvec(c(1, 2, 3))
#' makeprobsvec(c(0, 0, 0))
#'
#' @noRd
makeprobsvec <- function(p) {
  phat <- p / sum(p)
  phat[is.na(phat)] <- 0
  phat
}

# Coerce a cell_state_graph (or similar S4 wrapper) to an igraph; otherwise return the input.
# Stops with a clear message if the resulting object is not an igraph.
coerce_state_graph <- function(g) {
  if (methods::is(g, "cell_state_graph")) {
    if (!"graph" %in% slotNames(g)) {
      stop("cell_state_graph object is missing a 'graph' slot; cannot extract igraph.", call. = FALSE)
    }
    g <- g@graph
  }
  if (!igraph::is_igraph(g)) {
    cls <- paste(class(g), collapse = ",")
    stop(paste0("get_parents/get_children/get_siblings expect an igraph; received class ", cls), call. = FALSE)
  }
  g
}

#' This function takes a relative abundance matrix and calculates the probability matrix.
#' It normalizes each column by dividing by the column sum, and replaces any NA values with 0.
#'
#' @param a A numeric matrix representing relative abundances.
#' @return A numeric matrix where each column sums to 1, representing probabilities.
#' @importFrom Matrix t
#' @noRd
makeprobs <- function(a) {
  colSums <- apply(a, 2, sum)
  b <- Matrix::t(Matrix::t(a) / colSums)
  b[is.na(b)] <- 0
  b
}


#' This function calculates the Shannon entropy for a given probability matrix.
#'
#' @param p A numeric matrix where each row represents a probability distribution.
#' @return A numeric vector containing the Shannon entropy for each row of the input matrix.
#' @import Matrix
#' @examples
#' p <- matrix(c(0.2, 0.3, 0.5, 0.1, 0.1, 0.8), nrow = 2, byrow = TRUE)
#' shannon_entropy(p)
#' @noRd
shannon_entropy <- function(p) {
  # if (Matrix::rowMin(p) < 0 || (p) <=0)
  #  return(Inf)
  p.norm <- p / Matrix::rowSums(p)
  lg_pnorm <- log2(p.norm) * p.norm
  lg_pnorm[p.norm == 0] <- 0
  SE <- -Matrix::rowSums(lg_pnorm)
  return(SE)
}


#' This function calculates the Jensen-Shannon distance between a given matrix of
#' probability distributions and a specified pattern. The Jensen-Shannon distance
#' is a method of measuring the similarity between two probability distributions.
#'
#' @param x A matrix where each row represents a probability distribution.
#' @param pattern A numeric vector representing the pattern to compare against.
#' @return A numeric vector representing the pattern match score for each row in the matrix.
#' @examples
#' x <- matrix(c(0.2, 0.3, 0.5, 0.1, 0.4, 0.5), nrow = 2, byrow = TRUE)
#' pattern <- c(0.3, 0.3, 0.4)
#' js_dist_to_pattern(x, pattern)
#' @noRd
js_dist_to_pattern <- function(x, pattern) {
  stopifnot(ncol(x) == length(pattern))
  avg_x_pattern <- sweep(x, 2, pattern, "+") / 2
  JSdiv <- shannon_entropy(avg_x_pattern) -
    (shannon_entropy(x) + shannon_entropy(matrix(pattern, nrow = 1))) * 0.5
  JSdiv[is.infinite(JSdiv)] <- 1
  JSdiv[JSdiv < 0] <- 0
  JSdist <- sqrt(JSdiv)
  pattern_match_score <- 1 - JSdist
  return(pattern_match_score)
}

#' Measure Upregulation Effect
#'
#' #' This function calculates the effect size of upregulation by comparing
#' the self estimate to the maximum of other estimates.
#'
#' @param self_estimate A numeric value representing the self estimate.
#' @param other_estimates A numeric matrix where each row represents different estimates.
#'
#' @return A numeric vector representing the effect size of upregulation.
#'
#' @importFrom matrixStats rowMaxs
#' @noRd
measure_upregulation_effect <- function(self_estimate, other_estimates) {
  effect_size <- self_estimate - matrixStats::rowMaxs(other_estimates)
  return(effect_size)
}

#' Measure Downregulation Effect
#'
#' This function calculates the downregulation effect size by comparing the
#' self estimate to the maximum of other estimates.
#'
#' @param self_estimate A numeric vector representing the self estimate.
#' @param other_estimates A numeric matrix where each row represents different
#' estimates to compare against the self estimate.
#'
#' @return A numeric vector representing the effect size, calculated as the
#' difference between the maximum of other estimates and the self estimate.
#'
#' @importFrom matrixStats rowMaxs
#' @noRd
measure_downregulation_effect <- function(self_estimate, other_estimates) {
  effect_size <- matrixStats::rowMaxs(other_estimates) - self_estimate
  return(effect_size)
}

#' Measure Maintenance Effect
#'
#' This function calculates the maintenance effect size by comparing a self estimate
#' with other estimates. The effect size is computed as the inverse of the maximum
#' absolute difference between the self estimate and other estimates.
#'
#' @param self_estimate A numeric vector representing the self estimate.
#' @param other_estimates A numeric matrix where each row represents an estimate to compare against the self estimate.
#'
#' @return A numeric vector representing the effect size for each row in the other estimates.
#'
#' @importFrom matrixStats rowMaxs
#'
#' @examples
#' self_estimate <- c(1, 2, 3)
#' other_estimates <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9), nrow = 3)
#' measure_maintenance_effect(self_estimate, other_estimates)
#' @noRd
measure_maintenance_effect <- function(self_estimate, other_estimates) {
  effect_size <- 1 / matrixStats::rowMaxs(abs(other_estimates - as.vector(self_estimate)))
  return(effect_size)
}

#' Compute DEG yield summaries for a DEG result table
#' @keywords internal
compute_deg_yield <- function(deg_df, alpha = 0.05) {
  if (is.null(deg_df) || !is.data.frame(deg_df) || nrow(deg_df) == 0) {
    return(list(
      n_genes_written = 0,
      n_degs_sig = 0,
      n_degs_sig_up = 0,
      n_degs_sig_down = 0,
      n_padj_le_0.01 = 0,
      n_padj_le_0.05 = 0,
      n_padj_le_0.10 = 0
    ))
  }
  p_cols <- grep("p_value|pval", names(deg_df), value = TRUE)
  if (length(p_cols) == 0) {
    return(list(
      n_genes_written = nrow(deg_df),
      n_degs_sig = NA_integer_,
      n_degs_sig_up = NA_integer_,
      n_degs_sig_down = NA_integer_,
      n_padj_le_0.01 = NA_integer_,
      n_padj_le_0.05 = NA_integer_,
      n_padj_le_0.10 = NA_integer_
    ))
  }
  pvals <- deg_df[[p_cols[1]]]
  padj <- stats::p.adjust(pvals, method = "BH")
  lfc_cols <- grep("shrunken_lfc|raw_lfc|lfc", names(deg_df), value = TRUE)
  lfc <- if (length(lfc_cols) > 0) deg_df[[lfc_cols[1]]] else NA_real_

  sig_mask <- padj <= alpha
  n_sig <- sum(sig_mask, na.rm = TRUE)
  n_up <- sum(sig_mask & lfc > 0, na.rm = TRUE)
  n_down <- sum(sig_mask & lfc < 0, na.rm = TRUE)

  list(
    n_genes_written = nrow(deg_df),
    n_degs_sig = n_sig,
    n_degs_sig_up = n_up,
    n_degs_sig_down = n_down,
    n_padj_le_0.01 = sum(padj <= 0.01, na.rm = TRUE),
    n_padj_le_0.05 = sum(padj <= 0.05, na.rm = TRUE),
    n_padj_le_0.10 = sum(padj <= 0.10, na.rm = TRUE)
  )
}

#' Gene-level detection summaries by threshold
#' @keywords internal
summarize_detection_counts <- function(detection_mat, mask, thresholds = c(1, 2, 3), prefix = "") {
  if (!any(mask)) {
    return(stats::setNames(rep(0, length(thresholds)), paste0(prefix, thresholds)))
  }
  rs <- Matrix::rowSums(detection_mat[, mask, drop = FALSE])
  stats::setNames(vapply(thresholds, function(k) sum(rs >= k), numeric(1)), paste0(prefix, thresholds))
}

#' Compute mean expression from a fitted model efficiently
#' @keywords internal
compute_model_mean_expr <- function(model, new_data, type = "response") {
  if (!is.null(model$fitted.values)) {
    # Use stored fitted values when available to avoid recomputing predictions.
    return(mean(model$fitted.values, na.rm = TRUE))
  }
  tryCatch(
    {
      if (inherits(model, "speedglm")) {
        mean(speedglm:::predict.speedglm(model, newdata = new_data, type = type))
      } else {
        mean(stats::predict(model, newdata = new_data, type = type))
      }
    },
    error = function(e) {
      NA_real_
    }
  )
}

#' Count entries above per-gene thresholds using sparse matrices
#' @keywords internal
count_above_threshold_by_mask <- function(expr_mat, thresholds, mask) {
  idx <- which(mask)
  if (length(idx) == 0) {
    return(integer(nrow(expr_mat)))
  }
  counts <- integer(nrow(expr_mat))
  # expr_mat is assumed to be a dgCMatrix
  for (j in idx) {
    start <- expr_mat@p[j] + 1
    end <- expr_mat@p[j + 1]
    if (start <= end) {
      rows <- expr_mat@i[start:end] + 1
      vals <- expr_mat@x[start:end]
      over <- vals > thresholds[rows]
      if (any(over)) {
        counts[rows[over]] <- counts[rows[over]] + 1L
      }
    }
  }
  counts
}

#' Compute per-gene background rates (count scale) across cell types
#' @keywords internal
compute_background_thresholds_counts <- function(counts_mat,
                                                 library_sizes,
                                                 cell_types,
                                                 perturbation_labels,
                                                 bottom_frac = 0.25,
                                                 quantile_p = 0.99) {
  stopifnot(length(cell_types) == ncol(counts_mat))
  stopifnot(length(perturbation_labels) == ncol(counts_mat))
  stopifnot(length(library_sizes) == ncol(counts_mat))

  ct_levels <- unique(cell_types)
  rate_list <- list()
  for (ct in ct_levels) {
    ct_mask <- cell_types == ct
    ctrl_mask <- ct_mask & (perturbation_labels == "Control")
    pert_mask <- ct_mask & (perturbation_labels != "Control")
    ctrl_sum <- if (any(ctrl_mask)) Matrix::rowSums(counts_mat[, ctrl_mask, drop = FALSE]) else rep(NA_real_, nrow(counts_mat))
    pert_sum <- if (any(pert_mask)) Matrix::rowSums(counts_mat[, pert_mask, drop = FALSE]) else rep(NA_real_, nrow(counts_mat))
    ctrl_lib <- sum(library_sizes[ctrl_mask])
    pert_lib <- sum(library_sizes[pert_mask])
    ctrl_rate <- if (ctrl_lib > 0) ctrl_sum / ctrl_lib else rep(NA_real_, length(ctrl_sum))
    pert_rate <- if (pert_lib > 0) pert_sum / pert_lib else rep(NA_real_, length(pert_sum))
    rate_list[[ct]] <- pmin(ctrl_rate, pert_rate, na.rm = TRUE)
  }
  rate_mat <- do.call(cbind, rate_list)
  background_bottom <- pmax(1L, floor(bottom_frac * ncol(rate_mat)))
  bg_rate <- apply(rate_mat, 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v) == 0) {
      return(0)
    }
    v <- sort(v, decreasing = FALSE)
    take <- min(background_bottom, length(v))
    stats::median(v[seq_len(take)])
  })

  list(
    background_rate = bg_rate,
    quantile_p = quantile_p
  )
}

#' Count samples above background thresholds (count scale)
#' @keywords internal
count_above_background_counts <- function(counts_mat,
                                          background_rates,
                                          library_sizes,
                                          idx,
                                          quantile_p = 0.99,
                                          count_floor = 2L) {
  if (length(idx) == 0) {
    return(integer(nrow(counts_mat)))
  }
  stopifnot(length(background_rates) == nrow(counts_mat))
  stopifnot(length(library_sizes) == ncol(counts_mat))
  counts <- integer(nrow(counts_mat))
  for (j in idx) {
    start <- counts_mat@p[j] + 1
    end <- counts_mat@p[j + 1]
    if (start <= end) {
      rows <- counts_mat@i[start:end] + 1
      vals <- counts_mat@x[start:end]
      lam <- background_rates[rows] * library_sizes[j]
      thr <- stats::qpois(quantile_p, lam)
      thr[!is.finite(thr)] <- 0
      thr <- pmax(thr, count_floor)
      over <- vals >= thr
      if (any(over)) {
        counts[rows[over]] <- counts[rows[over]] + 1L
      }
    }
  }
  counts
}

.match_filter_mode <- function(filter_mode) {
  allowed <- c("global", "by_background_count")
  if (length(filter_mode) == 0) {
    stop("deg_filtering_mode must be one of: global, by_background_count")
  }
  mode <- filter_mode[1]
  if (!mode %in% allowed) {
    stop("deg_filtering_mode must be one of: global, by_background_count")
  }
  mode
}

#' Gene filter helper for DEG tests
#'
#' Selects genes based on detection thresholds with optional condition-aware logic.
#' 
#' @param expr_mat genes x samples sparse matrix of counts (or logical detections).
#' @param condition_vec character vector labeling samples as control vs perturb.
#' @param min_samples_detected integer threshold for detection.
#' @param mode either "global" (aggregate).
#'
#' @return integer indices of genes to keep.
#' @keywords internal
genes_to_test_from_detection <- function(expr_mat,
                                         condition_vec,
                                         min_samples_detected = 2,
                                         mode = c("global")) {
  mode <- match.arg(mode)
  stopifnot(ncol(expr_mat) == length(condition_vec))

  detection_mat <- expr_mat > 0
  detection_mat <- expr_mat > 0
  ctrl_mask <- tolower(condition_vec) == "control"
  perturb_mask <- !ctrl_mask

  which(Matrix::rowSums(detection_mat) >= min_samples_detected)
}

#' Select genes to test for differential expression
#'
#' Internal helper to choose genes based on detection thresholds, with optional
#' condition-aware logic.
#'
#' @param expr_over_thresh Matrix of expression values used for the legacy global filter.
#' @param detection_mat Logical/sparse matrix indicating whether each gene is detected in each pseudobulk.
#' @param perturbation_labels Character vector of perturbation labels (length = ncol of matrices).
#' @param detection_min_samples Minimum samples required for a gene to be considered detected
#'   (interpreted per mode: overall for global; per-arm above background for by_background_count).
#' @param filter_mode Gene filtering strategy ("global" legacy detection; "by_background_count" uses per-cell-type background rates).
#'
#' @return list with `genes_to_test` (integer indices) and `stats` (list of summary metrics).
#' @noRd
select_genes_for_deg <- function(expr_over_thresh,
                                 detection_mat,
                                 perturbation_labels,
                                 detection_min_samples = 1,
                                 filter_mode = c("global", "by_background_count"),
                                 min_mean_expr = NULL,
                                 cell_types = NULL,
                                 counts_mat = NULL,
                                 library_sizes = NULL,
                                  background_bottom_frac = 0.25,
                                  background_quantile_p = 0.99,
                                  background_count_floor = 2,
                                  trace = FALSE) {
  filter_mode <- .match_filter_mode(filter_mode)
  stopifnot(ncol(expr_over_thresh) == length(perturbation_labels))
  stopifnot(nrow(expr_over_thresh) == nrow(detection_mat))
  ctrl_mask <- perturbation_labels == "Control"
  perturb_mask <- perturbation_labels != "Control"

  ctrl_detects <- if (any(ctrl_mask)) Matrix::rowSums(detection_mat[, ctrl_mask, drop = FALSE]) else rep(0, nrow(detection_mat))
  perturb_detects <- if (any(perturb_mask)) Matrix::rowSums(detection_mat[, perturb_mask, drop = FALSE]) else rep(0, nrow(detection_mat))

  mean_mask <- rep(TRUE, nrow(expr_over_thresh))
  if (!is.null(min_mean_expr)) {
    ctrl_means <- if (any(ctrl_mask)) Matrix::rowMeans(expr_over_thresh[, ctrl_mask, drop = FALSE]) else rep(0, nrow(expr_over_thresh))
    perturb_means <- if (any(perturb_mask)) Matrix::rowMeans(expr_over_thresh[, perturb_mask, drop = FALSE]) else rep(0, nrow(expr_over_thresh))
    mean_mask <- pmax(ctrl_means, perturb_means) >= min_mean_expr
  }

  if (filter_mode == "by_background_count") {
    if (is.null(counts_mat) || is.null(library_sizes) || is.null(cell_types)) {
      stop("counts_mat, library_sizes, and cell_types must be provided for by_background_count filtering.")
    }
    bg <- compute_background_thresholds_counts(
      counts_mat = counts_mat,
      library_sizes = library_sizes,
      cell_types = cell_types,
      perturbation_labels = perturbation_labels,
      bottom_frac = background_bottom_frac,
      quantile_p = background_quantile_p
    )
    ctrl_counts <- count_above_background_counts(
      counts_mat = counts_mat,
      background_rates = bg$background_rate,
      library_sizes = library_sizes,
      idx = which(ctrl_mask),
      quantile_p = background_quantile_p,
      count_floor = background_count_floor
    )
    pert_counts <- count_above_background_counts(
      counts_mat = counts_mat,
      background_rates = bg$background_rate,
      library_sizes = library_sizes,
      idx = which(perturb_mask),
      quantile_p = background_quantile_p,
      count_floor = background_count_floor
    )
    keep_mask <- (ctrl_counts >= detection_min_samples) | (pert_counts >= detection_min_samples)
    genes_to_test <- intersect(which(keep_mask), which(mean_mask))
  } else {
    genes_to_test <- genes_to_test_from_detection(
      expr_mat = detection_mat,
      condition_vec = perturbation_labels,
      min_samples_detected = detection_min_samples,
      mode = "global"
    )
    genes_to_test <- intersect(genes_to_test, which(mean_mask))
    bg <- list(background_rate = NULL)
  }

  det_ctrl <- summarize_detection_counts(detection_mat, ctrl_mask, prefix = "n_genes_detect_control_ge")
  det_perturb <- summarize_detection_counts(detection_mat, perturb_mask, prefix = "n_genes_detect_perturb_ge")

  drop_both_lt_k <- sum(Matrix::rowSums(detection_mat) < detection_min_samples & mean_mask)

  stats <- c(
    list(
      n_genes_total = nrow(expr_over_thresh),
      n_genes_tested = length(genes_to_test),
      n_genes_excluded_by_background_counts = if (filter_mode == "by_background_count") nrow(expr_over_thresh) - length(genes_to_test) else NA_real_,
      n_genes_all_zero_both = sum(ctrl_detects == 0 & perturb_detects == 0),
      n_genes_zero_ctrl = sum(ctrl_detects == 0),
      n_genes_zero_perturb = sum(perturb_detects == 0),
      n_genes_dropped_both_lt_k = drop_both_lt_k,
      n_genes_dropped_below_mean = sum(!mean_mask),
      filter_mode = filter_mode,
      condition_min_samples_detected = detection_min_samples,
      background_min_samples_over_threshold = if (filter_mode == "by_background_count") detection_min_samples else NA_real_,
      min_mean_expr = min_mean_expr
    ),
    if (filter_mode == "by_background_count" && !is.null(bg$background_rate)) {
      rate_quant <- stats::quantile(bg$background_rate, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
      lambda_quant <- rate_quant * stats::median(library_sizes, na.rm = TRUE)
      list(
        background_rate_q25 = rate_quant[1],
        background_rate_median = rate_quant[2],
        background_rate_q75 = rate_quant[3],
        background_lambda_q25 = lambda_quant[1],
        background_lambda_median = lambda_quant[2],
        background_lambda_q75 = lambda_quant[3],
        background_quantile_p = background_quantile_p,
        background_count_floor = background_count_floor
      )
    } else {
      list(
        background_rate_q25 = NA_real_,
        background_rate_median = NA_real_,
        background_rate_q75 = NA_real_,
        background_lambda_q25 = NA_real_,
        background_lambda_median = NA_real_,
        background_lambda_q75 = NA_real_,
        background_quantile_p = NA_real_,
        background_count_floor = NA_real_
      )
    },
    as.list(det_ctrl),
    as.list(det_perturb)
  )

  list(
    genes_to_test = genes_to_test,
    stats = stats,
    background_rates = if (filter_mode == "by_background_count") bg$background_rate else NULL
  )
}

#' Get Parent Nodes in a State Graph
#'
#' This function retrieves the parent nodes of a given cell state in a state graph.
#'
#' @param state_graph An igraph object representing the state graph.
#' @param cell_state The specific cell state for which to find parent nodes.
#'
#' @return A character vector of parent node names. If there are no parent nodes, an empty character vector is returned.
#'
#' @import igraph
#'
#' @examples
#' # Assuming `state_graph` is a pre-defined igraph object and `cell_state` is a valid node in the graph
#' parents <- get_parents(state_graph, cell_state)
#' print(parents)
#' @export
get_parents <- function(state_graph, cell_state) {
  graph_obj <- coerce_state_graph(state_graph)
  if (!cell_state %in% igraph::V(graph_obj)$name) {
    return(character(0))
  }
  parents <- igraph::neighbors(graph_obj, cell_state, mode = "in")
  if (length(parents) > 0) {
    return(parents$name)
  } else {
    return(c())
  }
}

#' Recursively Get All Ancestor Parents in a State Graph
#'
#' This function retrieves all upstream ancestor parents for a given cell state.
#' It guards against cycles by tracking visited nodes.
#'
#' @param state_graph An igraph or cell_state_graph object.
#' @param cell_state The cell state for which to find all ancestor parents.
#' @param visited Internal recursion accumulator of visited nodes.
#'
#' @return A character vector of unique ancestor parent node names.
#' @export
get_all_parents <- function(state_graph, cell_state, visited = character()) {
  if (cell_state %in% visited) {
    return(character())
  }

  direct_parents <- get_parents(state_graph, cell_state)
  if (length(direct_parents) == 0 || all(is.na(direct_parents))) {
    return(character())
  }

  direct_parents <- unique(stats::na.omit(direct_parents))
  ancestor_parents <- unlist(
    lapply(
      direct_parents,
      function(parent_node) get_all_parents(state_graph, parent_node, c(visited, cell_state))
    ),
    use.names = FALSE
  )

  unique(c(direct_parents, ancestor_parents))
}

#' Get Children of a Cell State in a State Graph
#'
#' This function retrieves the children of a given cell state in a state graph.
#'
#' @param state_graph An igraph object representing the state graph.
#' @param cell_state A vertex in the state graph for which to find the children.
#' @return A character vector of the names of the children of the given cell state. If there are no children, an empty character vector is returned.
#' @import igraph
#' @export
get_children <- function(state_graph, cell_state) {
  graph_obj <- coerce_state_graph(state_graph)
  if (!cell_state %in% igraph::V(graph_obj)$name) {
    return(character(0))
  }
  children <- igraph::neighbors(graph_obj, cell_state, mode = "out")
  if (length(children) > 0) {
    return(children$name)
  } else {
    return(c())
  }
}

#' Get the siblings of a state in a state transition graph
#'
#' This function retrieves the sibling states of a given cell state in a state transition graph.
#' Sibling states are defined as states that share the same parent state.
#'
#' @param state_graph An igraph object representing the state transition graph.
#' @param cell_state A character string representing the cell state for which to find siblings.
#'
#' @return A character vector of sibling states. If the cell state has no parents, an empty vector is returned.
#'
#' @import igraph
#' @export
get_siblings <- function(state_graph, cell_state) {
  parents <- get_parents(state_graph, cell_state)
  if (length(parents) > 0) {
    graph_obj <- coerce_state_graph(state_graph)
    siblings <- igraph::neighbors(graph_obj, parents, mode = "out")
    siblings <- setdiff(siblings$name, cell_state) # exclude self
    return(siblings)
  } else {
    return(c())
  }
}


#' Score Genes for Expression Pattern
#'
#' This function scores genes based on their expression patterns in a given cell state. It takes into account the expression estimates of the cell state, its parents, children, and siblings in a state graph.
#'
#' @param cell_state A character string representing the cell state to be analyzed.
#' @param gene_patterns A data frame containing gene patterns with gene IDs and their interpretations.
#' @param state_graph An igraph object representing the state graph.
#' @param estimate_matrix A matrix of expression estimates with genes as rows and cell states as columns.
#' @param state_term A character string representing the term used for cell groups. Default is "cell_group".
#' @param cores An integer specifying the number of cores to use for parallel processing. Default is 1.
#'
#' @return A data frame with gene patterns and their corresponding activity scores.
#'
#' @importFrom tidyr tibble unnest
#' @importFrom dplyr mutate case_when
#' @importFrom Matrix rowSums
#'
#' @noRd
score_genes_for_expression_pattern <- function(cell_state, gene_patterns, state_graph, estimate_matrix, state_term = "cell_group", cores = 1) {
  parents <- get_parents(state_graph, cell_state) # igraph::neighbors(state_graph, cell_state, mode="in")
  parents <- intersect(parents, colnames(estimate_matrix))

  children <- get_children(state_graph, cell_state) # igraph::neighbors(state_graph, cell_state, mode="out")
  children <- intersect(children, colnames(estimate_matrix))

  siblings <- get_siblings(state_graph, cell_state) # igraph::neighbors(state_graph, parents, mode="out")
  siblings <- intersect(siblings, colnames(estimate_matrix))

  # states_in_contrast = c(cell_state, parents, children, siblings) %>% unique()

  expr_df <- tidyr::tibble(gene_id = row.names(estimate_matrix))


  self_estimates <- estimate_matrix[gene_patterns$gene_id, cell_state, drop = FALSE]
  parents_estimates <- estimate_matrix[gene_patterns$gene_id, c(parents), drop = FALSE]
  parents_and_sib_estimates <- estimate_matrix[gene_patterns$gene_id, c(parents, siblings), drop = FALSE]

  children_estimates <- estimate_matrix[gene_patterns$gene_id, c(children), drop = FALSE]

  self_and_parent <- exp(estimate_matrix[gene_patterns$gene_id, c(cell_state, parents), drop = FALSE])
  self_and_parent <- self_and_parent / Matrix::rowSums(self_and_parent) # normalize so that rows sum to 1

  self_parent_sibs <- exp(estimate_matrix[gene_patterns$gene_id, c(cell_state, parents, siblings), drop = FALSE])
  self_parent_sibs <- self_parent_sibs / Matrix::rowSums(self_parent_sibs) # normalize so that rows sum to 1


  # self_estimates = data_mat[gene_patterns$gene_id, "cell_state_shrunken_lfc", drop=FALSE] %>% as.matrix()
  # parents_estimates = data_mat[gene_patterns$gene_id, parent_cols, drop=FALSE] #%>% as.matrix()
  #
  # parents_and_sib_estimates = data_mat[gene_patterns$gene_id, c(parent_cols, sibling_cols), drop=FALSE] %>% as.matrix()
  #
  # self_and_parent = exp(data_mat[gene_patterns$gene_id, c("cell_state_shrunken_lfc", parent_cols), drop=FALSE]) %>% as.matrix()
  # self_and_parent = self_and_parent / Matrix::rowSums(self_and_parent) #normalize so that rows sum to 1
  #
  # self_parent_sibs = exp(data_mat[gene_patterns$gene_id, c("cell_state_shrunken_lfc", parent_cols, sibling_cols), drop=FALSE]) %>% as.matrix()
  # self_parent_sibs = self_parent_sibs / Matrix::rowSums(self_parent_sibs) #normalize so that rows sum to 1

  # num_parents <- length(parents)
  # num_siblings <- length(siblings)
  gene_patterns_and_scores <- gene_patterns %>%
    tidyr::unnest(interpretation) %>%
    # group_by(interpretation) %>%
    # mutate(pattern_match_score =
    #          case_when(interpretation %in% c("Absent") ~ 0,
    #                    interpretation %in% c("Maintained") ~ js_dist_to_pattern(self_and_parent,c(1, rep(1, num_parents))),
    #                    interpretation %in% c("Selectively maintained", "Specifically maintained") ~ js_dist_to_pattern(self_parent_sibs, c(1, rep(1, num_parents), rep(0, num_siblings))),
    #                    interpretation %in% c("Upregulated", "Activated") ~ js_dist_to_pattern(self_and_parent, c(1, rep(0, num_parents))),
    #                    interpretation %in% c("Selectively upregulated", "Specifically upregulated", "Selectively activated", "Specifically activated") ~ js_dist_to_pattern(self_parent_sibs, c(1, rep(0, num_parents), rep(0, num_siblings))),
    #                    interpretation %in% c("Downregulated", "Deactivated") ~ js_dist_to_pattern(self_and_parent, c(0, rep(1, num_parents))),
    #                    interpretation %in% c("Selectively downregulated", "Specifically downregulated", "Selectively deactivated", "Specifically deactivated") ~ js_dist_to_pattern(self_parent_sibs, c(0, rep(1, num_parents), rep(0, num_siblings))),
    #                    TRUE ~ 0)
    # ) %>%
    # group_by(interpretation) %>%
    mutate(
      pattern_activity_score =
        dplyr::case_when(
          interpretation %in% c("Absent") ~ 0,
          interpretation %in% c("Maintained") ~ measure_maintenance_effect(self_estimates, parents_estimates),
          interpretation %in% c("Selectively maintained", "Specifically maintained") ~ measure_maintenance_effect(self_estimates, parents_and_sib_estimates),
          interpretation %in% c("Upregulated", "Activated") ~ measure_upregulation_effect(self_estimates, parents_estimates),
          interpretation %in% c("Precursor-specific") ~ measure_upregulation_effect(self_estimates, children_estimates),
          interpretation %in% c("Precursor-depleted") ~ measure_downregulation_effect(self_estimates, children_estimates),
          interpretation %in% c("Selectively upregulated", "Specifically upregulated", "Selectively activated", "Specifically activated") ~ measure_upregulation_effect(self_estimates, parents_and_sib_estimates),
          interpretation %in% c("Downregulated", "Deactivated") ~ measure_downregulation_effect(self_estimates, parents_estimates),
          interpretation %in% c("Selectively downregulated", "Specifically downregulated", "Selectively deactivated", "Specifically deactivated") ~ measure_downregulation_effect(self_estimates, parents_and_sib_estimates),
          TRUE ~ 0
        )
    )
  return(gene_patterns_and_scores)
}

#' helper function
#' @noRd
unnest_degs <- function(ccs,
                        cell_states,
                        label_nodes_by) {
  cell_states <- cell_states %>%
    dplyr::filter(is.na(gene_classes) == FALSE) %>%
    tidyr::unnest(gene_class_scores) %>%
    dplyr::select(cell_state, gene_id, interpretation, pattern_match_score, pattern_activity_score)

  cell_states <- dplyr::left_join(cell_states,
    rowData(ccs@cds) %>% tidyr::as_tibble() %>% dplyr::select(id, gene_short_name),
    by = c("gene_id" = "id")
  )

  cell_states <- dplyr::left_join(cell_states,
    collect_psg_node_metadata(ccs, color_nodes_by = NULL, group_nodes_by = NULL, label_nodes_by = label_nodes_by),
    by = c("cell_state" = "id")
  ) %>%
    dplyr::rename(cell_type = label_nodes_by)

  return(cell_states)
}


#' Estimate Ambient RNA
#'
#' This function estimates the ambient RNA in a given dataset.
#'
#' @param ccs A cell count matrix or similar object.
#' @param abs_expr_thresh Absolute expression threshold. Default is 1e-3.
#' @param min_samples_detected Minimum number of samples in which a gene must be detected. Default is 2.
#' @param min_cells_per_pseudobulk Minimum number of cells per pseudobulk. Default is 3.
#' @param cores Number of cores to use for parallel processing. Default is 1.
#' @param gene_ids Optional vector of gene IDs to subset the data. Default is NULL.
#' @param group_nodes_by Optional column name to group nodes by. Default is NULL.
#' @param ... Additional arguments passed to other functions.
#'
#' @return A list containing the ambient RNA coefficients and related statistics.
#' @export
#'
#' @examples
#' # Example usage:
#' ambient_rna <- estimate_ambient_rna(ccs)
estimate_ambient_rna <- function(ccs,
                                 abs_expr_thresh = 1e-10,
                                 min_samples_detected = 2,
                                 min_cells_per_pseudobulk = 3,
                                 cores = 1,
                                 gene_ids = NULL,
                                 group_nodes_by = NULL,
                                 ...) {
  if (is.null(group_nodes_by)) {
    pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, cell_agg_fun = "sum")
    state_term <- "cell_group"
  } else {
    pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, state_col = group_nodes_by, cell_agg_fun = "sum")
    state_term <- group_nodes_by
  }


  if (is.null(gene_ids) == FALSE) {
    pb_cds <- pb_cds[gene_ids, ]
  }


  # FIXME: assess whether we actually want to do these filtering steps:
  # expr_over_thresh = threshold_expression_matrix(normalized_counts(pb_cds, "size_only", pseudocount = 0), ...)
  expr_over_thresh <- normalized_counts(pb_cds, "size_only", pseudocount = 0)
  genes_to_test <- which(Matrix::rowSums(expr_over_thresh) >= min_samples_detected)
  pb_cds <- pb_cds[genes_to_test, ]

  colData(pb_cds)$Size_Factor <- colData(pb_cds)$num_cells_in_group

  # mean_expr = Matrix::rowMeans(normalized_counts(pb_cds, norm_method="size_only", pseudocount=0))
  # max_expr = DelayedMatrixStats::rowMaxs(normalized_counts(pb_cds, norm_method="size_only", pseudocount=0))
  # mean_v_max = mean_expr / max_expr
  # mean_v_max = mean_v_max[max_expr > 0]
  # median_mean_v_max = median(mean_v_max)
  # message(paste("ambient RNA estimate: ", median_mean_v_max))
  #
  # colData(pb_cds)$Size_Factor = colData(pb_cds)$Size_Factor / median_mean_v_max

  pseudobulks_to_test <- which(colData(pb_cds)$num_cells_in_group >= min_cells_per_pseudobulk)

  message("fitting ambient regression models")
  pb_cds <- pb_cds[, pseudobulks_to_test]

  # Collect background estimate
  pb_ambient <- fit_models(pb_cds,
    model_formula_str = "~ 1",
    cores = cores
  )


  message("\tcollecting coefficients")
  ambient_coeffs <- collect_coefficients_for_shrinkage(pb_cds, pb_ambient, abs_expr_thresh, term_to_keep = "(Intercept)")

  rm(pb_ambient)
  gc()

  # Scale the "number of cells" up by the fraction of ambient RNA to arrive
  # at transcript count estimates coming from the soup
  # colData(pb_cds)$Size_Factor = colData(pb_cds)$Size_Factor / median_mean_v_max


  # FIXME:
  # automatic estimate of ambient fraction. Total heuristic, replace with below-the-knee estimate

  message("\testimating background")
  mean_expr <- Matrix::rowMeans(normalized_counts(pb_cds, norm_method = "size_only", pseudocount = 0))
  max_expr <- DelayedMatrixStats::rowMaxs(normalized_counts(pb_cds, norm_method = "size_only", pseudocount = 0))
  mean_v_max <- mean_expr / max_expr
  mean_v_max <- mean_v_max[max_expr > 0]
  median_mean_v_max <- median(mean_v_max)
  message(paste("ambient RNA estimate: ", median_mean_v_max))

  ambient_coeffs$coefficients <- ambient_coeffs$coefficients + log(median_mean_v_max)
  ambient_coeffs$median_mean_v_max <- median_mean_v_max
  ambient_coeffs$max_expr <- max_expr
  ambient_coeffs$mean_v_max <- mean_v_max

  # ambient_coeffs$stdev.unscaled = ambient_coeffs$stdev.unscaled

  return(ambient_coeffs)
}


#' Compare Genes Over Graph
#'
#' This function compares gene expression over a given state graph.
#'
#' @param ccs Cell count summary object.
#' @param state_graph A graph object representing the state graph.
#' @param gene_ids A vector of gene IDs to be assessed. Default is NULL.
#' @param group_nodes_by A column name to group nodes by. Default is NULL.
#' @param assembly_group A specific assembly group to assess. Default is NULL.
#' @param label_nodes_by A label for nodes. Default is "cell_state".
#' @param states_to_assess A list of states to assess. Default is an empty list.
#' @param nuisance_model_formula_str A string representing the nuisance model formula. Default is "0".
#' @param log_fc_thresh Log fold change threshold. Default is 1.
#' @param abs_expr_thresh Absolute expression threshold. Default is 1e-3.
#' @param sig_thresh Significance threshold. Default is 0.05.
#' @param min_samples_detected Minimum number of samples detected. Default is 2.
#' @param min_cells_per_pseudobulk Minimum number of cells per pseudobulk. Default is 3.
#' @param cores Number of cores to use for parallel processing. Default is 1.
#' @param cv_threshold Coefficient of variation threshold. Default is 10.
#' @param ... Additional arguments.
#'
#' @return A tibble containing gene class scores for each cell state.
#'
#' @examples
#' # Example usage:
#' # result <- compare_genes_over_graph(ccs, state_graph, gene_ids = c("gene1", "gene2"))
#'
#' @importFrom dplyr select mutate filter group_by rename left_join
#' @importFrom purrr map map2 possibly
#' @importFrom tidyr unnest nest
#' @importFrom igraph graph_from_data_frame V
#' @importFrom Matrix rowSums
#' @importFrom stringr str_replace_all
#' @importFrom tibble tibble
#'
#' @export
compare_genes_over_graph <- function(ccs,
                                     state_graph,
                                     gene_ids = NULL,
                                     group_nodes_by = NULL,
                                     assembly_group = NULL,
                                     label_nodes_by = "cell_state",
                                     states_to_assess = list(),
                                     nuisance_model_formula_str = "0",
                                     # ambient_coeffs = NULL,
                                     log_fc_thresh = 1,
                                     abs_expr_thresh = 1e-3,
                                     sig_thresh = 0.05,
                                     min_samples_detected = 2,
                                     min_cells_per_pseudobulk = 3,
                                     cores = 1,
                                     cv_threshold = 100,
                                     ...) {
  if (is.null(group_nodes_by)) {
    pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, cell_agg_fun = "sum")
    state_term <- "cell_group"
  } else {
    pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, state_col = group_nodes_by, cell_agg_fun = "sum")
    state_term <- group_nodes_by
  }

  # if we want to run it by assembly group
  if (is.null(assembly_group) == FALSE) {
    pb_cds <- hooke:::add_covariate(ccs, pb_cds, "assembly_group")
    pb_cds <- pb_cds[, colData(pb_cds)$assembly_group == assembly_group]

    if (is(state_graph, "igraph")) {
      state_graph <- igraph::as_data_frame(state_graph)
    }
    state_graph <- state_graph[state_graph$assembly_group == assembly_group, ]
  }


  if (!is(state_graph, "igraph")) {
    state_graph <- state_graph %>% igraph::graph_from_data_frame()
  }

  if (is.null(gene_ids) == FALSE) {
    pb_cds <- pb_cds[intersect(rownames(pb_cds), gene_ids), ]
  }

  # expr_over_thresh = threshold_expression_matrix(normalized_counts(pb_cds, "size_only", pseudocount = 0), ...)
  expr_over_thresh <- monocle3::normalized_counts(pb_cds, "size_only", pseudocount = 0)
  genes_to_test <- which(Matrix::rowSums(expr_over_thresh) >= min_samples_detected)
  pb_cds <- pb_cds[genes_to_test, ]

  pseudobulks_to_test <- which(colData(pb_cds)$num_cells_in_group >= min_cells_per_pseudobulk)


  # num_cell_types = colData(pb_cds) %>% as.data.frame %>% group_by(cell_group) %>% summarise(n = sum(num_cells_in_group))
  # num_cells = colData(pb_cds) %>% as.data.frame %>%  group_by(cell_group) %>% summarise(n = sum(num_cells_in_group)) %>% pull(n)
  # names(num_cells) =  colData(pb_cds) %>% as.data.frame %>%  group_by(cell_group) %>% pull(cell_group)

  message("fitting regression models")
  pb_cds <- pb_cds[, pseudobulks_to_test]

  # subset to just the graph cells
  pb_cds <- pb_cds[, colData(pb_cds)$cell_group %in% igraph::V(state_graph)$name]

  colData(pb_cds)$Size_Factor <- colData(pb_cds)$num_cells_in_group

  full_model_str <- paste0("~ 0 + cell_group")
  nuisance_model_formula_str <- stringr::str_replace_all(nuisance_model_formula_str, "~", "")

  if (nuisance_model_formula_str != "0") {
    full_model_str <- paste0(full_model_str, " + ", nuisance_model_formula_str)
  }

  pb_group_models <- monocle3::fit_models(pb_cds,
    model_formula_str = full_model_str,
    cores = cores
  ) %>% dplyr::select(gene_short_name, id, model, model_summary, status)

  message("      collecting coefficients")

  n <- dim(pb_cds)[2]
  pb_coeffs <- collect_coefficients_for_shrinkage(pb_cds, pb_group_models, abs_expr_thresh, term_to_keep = "cell_group")

  if (length(states_to_assess) == 0) {
    states_to_assess <- intersect(as.character(unique(colData(pb_cds)[, state_term])), unlist(igraph::V(state_graph)$name))
  } else {
    states_to_assess <- intersect(unlist(states_to_assess), unlist(igraph::V(state_graph)$name))
  }
  cell_states <- tidyr::tibble(cell_state = states_to_assess)

  # browser()
  # I made some adjustments to this to deal with the case where there is no ambient expression, but now the join seems to be failing and there is no shrunken LFC values in the result
  # debugonce(compare_genes_in_cell_state)
  cell_states <- cell_states %>%
    dplyr::mutate(gene_classes = purrr::map(
      .f = purrr::possibly(
        compare_genes_in_cell_state, NA_real_
      ),
      .x = cell_state,
      state_graph = state_graph,
      # ambient_estimate_matrix = ambient_coeffs$coefficients,
      # ambient_stderr_matrix = ambient_coeffs$stdev.unscaled,
      estimate_matrix = pb_coeffs$coefficients,
      stderr_matrix = pb_coeffs$stdev.unscaled,
      state_term = state_term,
      log_fc_thresh = log_fc_thresh,
      abs_expr_thresh = abs_expr_thresh,
      cv_threshold = cv_threshold,
      n = n,
      sig_thresh = sig_thresh,
      cores = cores
    ))

  cell_states <- cell_states %>%
    filter(is.na(gene_classes) == FALSE) %>%
    dplyr::mutate(gene_class_scores = purrr::map2(
      .f = purrr::possibly(score_genes_for_expression_pattern, NA_real_),
      .x = cell_state,
      .y = gene_classes,
      state_graph,
      pb_coeffs$coefficients
    )) %>%
    dplyr::select(-gene_classes) # otherwise it is duplicated

  # cell_states = cell_states %>% tidyr::unnest(gene_class_scores) %>%
  #   left_join(rowData(pb_cds) %>% as.data.frame %>% dplyr::select(id, gene_short_name), by = c("gene_id" = "id")) %>%
  #   group_by(cell_state) %>% tidyr::nest() %>% dplyr::rename(gene_class_scores = data)

  cell_states <- cell_states %>%
    tidyr::unnest(gene_class_scores) %>%
    dplyr::left_join(
      rowData(pb_cds) %>% as.data.frame() %>% dplyr::select(id, gene_short_name),
      by = c("gene_id" = "id")
    ) %>%
    dplyr::group_by(cell_state) %>%
    tidyr::nest() %>%
    dplyr::rename(gene_class_scores = data)

  rm(pb_group_models)
  return(cell_states)
}


#' Collect Coefficients for Shrinkage
#'
#' This function collects coefficients for shrinkage from a given cell data set (cds) and model table (model_tbl).
#' It calculates the dispersion, mean expression, and other statistics for each model in the table.
#'
#' @param cds A cell data set object.
#' @param model_tbl A table containing models and their summaries.
#' @param abs_expr_thresh Absolute expression threshold for filtering.
#' @param term_to_keep The term to keep in the coefficient table.
#'
#' @return A tibble containing coefficients, standard deviations, sigma, degrees of freedom, trend, estimated dispersion, and fitted dispersion.
#'
#' @details
#' The function performs the following steps:
#' \itemize{
#'   \item Mutates the model table to include dispersion values.
#'   \item Calculates mean expression for each model.
#'   \item Fits a generalized additive model (GAM) to the log of dispersion values.
#'   \item Updates the model summary with fitted dispersion values.
#'   \item Extracts raw coefficients and extra model statistics.
#'   \item Joins the raw coefficient table with extra model statistics.
#'   \item Filters and mutates the coefficient table based on the term to keep.
#'   \item Handles failed gene models by setting their estimates and standard errors to NA.
#'   \item Pivots the coefficient and standard error tables.
#'   \item Calculates sigma and unscaled standard deviations.
#' }
#'
#' @examples
#' \dontrun{
#' coefs_for_shrinkage <- collect_coefficients_for_shrinkage(cds, model_tbl, abs_expr_thresh, term_to_keep)
#' }
#'
#' @import dplyr
#' @import purrr
#' @import tidyr
#' @import mgcv
#' @import speedglm
#' @import tibble
#' @import stringr
#' @importFrom stats predict
#' @importFrom utils head
#' @export
collect_coefficients_for_shrinkage <- function(cds, model_tbl, abs_expr_thresh, term_to_keep) {
  model_tbl <- model_tbl %>%
    dplyr::mutate(dispersion = purrr::map2(
      .f = purrr::possibly(
        extract_dispersion_helper, NA_real_
      ), .x = model,
      .y = model_summary
    )) %>%
    tidyr::unnest(dispersion)

  mean_expr_helper <- function(model, new_data, type = "response") {
    compute_model_mean_expr(model, new_data = new_data, type = type)
  }

  model_tbl <- model_tbl %>%
    dplyr::mutate(mean_expr = purrr::map(model, mean_expr_helper, new_data = colData(cds) %>% as.data.frame())) %>%
    tidyr::unnest(mean_expr)
  model_tbl$disp_fit <- rep(1.0, nrow(model_tbl))

  ok_models <- sum(model_tbl$status != "FAIL", na.rm = TRUE)
  message(sprintf("dispersion fit: %d/%d models OK", ok_models, nrow(model_tbl)))

  gam_df <- model_tbl %>%
    dplyr::filter(status != "FAIL") %>%
    dplyr::filter(is.finite(dispersion), is.finite(mean_expr))

  if (nrow(gam_df) >= 5 && length(unique(gam_df$mean_expr)) > 1) {
    tryCatch(
      {
        disp_fit <- mgcv::gam(log(dispersion) ~ s(log(mean_expr), bs = "cs"), data = gam_df)
        model_tbl$disp_fit <- exp(predict(disp_fit, newdata = model_tbl))
      },
      error = function(e) {
        message("dispersion GAM failed, falling back to raw dispersion; reason: ", e$message)
        model_tbl$disp_fit <- ifelse(is.finite(model_tbl$dispersion), model_tbl$dispersion, 1.0)
      }
    )
  } else {
    message("insufficient data for dispersion GAM; using raw dispersion as fit")
    model_tbl$disp_fit <- ifelse(is.finite(model_tbl$dispersion), model_tbl$dispersion, 1.0)
  }

  # model_tbl$disp_fit = 1

  model_tbl <- update_summary(model_tbl, dispersion_type = "fitted")
  print(head(model_tbl))

  print("\tdispersions updated")

  raw_coefficient_table <- coefficient_table(model_tbl)

  # print (head(raw_coefficient_table))
  raw_coefficient_table %>%
    select(id, term, estimate) %>%
    print()


  extract_extra_model_stats <- function(model, newdata) {
    if (class(model)[1] == "speedglm") {
      extra_stats <- tibble(RSS = model$RSS, df.residual = model$df, mean_expr = mean(predict(model, newdata = newdata)))
      return(extra_stats)
    } else {
      extra_stats <- tibble(RSS = NA_real_, df.residual = NA_real_, mean_expr = NA_real_)
      return(extra_stats)
    }
  }

  print("\tcomputing extra model stats")

  extra_model_stats <- model_tbl %>%
    dplyr::mutate(extra_stats = purrr::map(.f = purrr::possibly(
      extract_extra_model_stats, NA_real_
    ), .x = model, newdata = colData(cds) %>% as.data.frame())) %>%
    dplyr::select(id, extra_stats) %>%
    tidyr::unnest(extra_stats)

  raw_coefficient_table <- left_join(raw_coefficient_table, extra_model_stats %>% dplyr::select(id, RSS, df.residual), by = "id") %>%
    # left_join(model_tbl %>% select(id, disp_fit, dispersion), by = "id") %>%
    # coefficient_table(pb_group_models) %>%
    # dplyr::select(gene_short_name, id, term, estimate, std_err, p_value, status) %>%
    filter(grepl(term_to_keep, term)) %>%
    mutate(term = stringr::str_replace_all(term, term_to_keep, "")) %>%
    mutate(term = stringr::str_replace(term, "\\(\\)", "Intercept"))

  fail_gene_ids <- model_tbl %>%
    filter(status == "FAIL") %>%
    select(id)
  term_to_keep_levels <- levels(as.factor(colData(cds)[, term_to_keep]))
  # term_table = tibble(term=stringr::str_c(term_to_keep, term_to_keep_levels))
  term_table <- tibble(term = term_to_keep_levels)

  fail_coeff_rows <- tidyr::crossing(fail_gene_ids, term_table) %>% mutate(estimate = NA_real_)
  raw_coefficient_table <- raw_coefficient_table %>%
    mutate(estimate = if_else(id %in% fail_gene_ids$id, NA_real_, estimate))
  # raw_coefficient_table = bind_rows(raw_coefficient_table, fail_coeff_rows)

  estimate_matrix <- raw_coefficient_table %>% dplyr::select(id, term, estimate)
  if (term_to_keep != "(Intercept)") {
    estimate_matrix <- estimate_matrix %>% mutate(term = factor(term, levels = term_to_keep_levels))
  }
  estimate_matrix <- estimate_matrix %>% mutate(id = factor(id, levels = model_tbl$id))

  print("\tpivoting coefficient table:")
  # print(head(estimate_matrix))
  estimate_matrix <- estimate_matrix %>% tidyr::pivot_wider(names_from = term, values_from = estimate, id_expand = TRUE, values_fill = 0)

  gene_ids <- estimate_matrix$id
  estimate_matrix$id <- NULL
  estimate_matrix <- as.matrix(estimate_matrix)
  row.names(estimate_matrix) <- gene_ids
  colnames(estimate_matrix) <- as.character(colnames(estimate_matrix))

  stderr_matrix <- raw_coefficient_table %>% dplyr::select(id, term, std_err)
  if (term_to_keep != "(Intercept)") {
    stderr_matrix <- stderr_matrix %>% mutate(term = factor(term, levels = term_to_keep_levels))
  }
  stderr_matrix <- stderr_matrix %>% mutate(id = factor(id, levels = model_tbl$id))

  print("\tpivoting coefficient stderr table")
  stderr_matrix <- stderr_matrix %>% tidyr::pivot_wider(names_from = term, values_from = std_err, id_expand = TRUE, values_fill = 0)

  gene_ids <- stderr_matrix$id
  stderr_matrix$id <- NULL
  stderr_matrix <- as.matrix(stderr_matrix)
  row.names(stderr_matrix) <- gene_ids
  colnames(stderr_matrix) <- as.character(colnames(stderr_matrix))

  # collect the ids of any genes that threw an exception in fit_models and
  # set their estimates and std_errors to NA

  if (length(fail_gene_ids$id) > 0) {
    print("\tzero-ing out failed gene models")
    estimate_matrix[fail_gene_ids$id, ] <- log(abs_expr_thresh)
    stderr_matrix[fail_gene_ids$id, ] <- Inf
  }


  sigma_df <- raw_coefficient_table %>%
    dplyr::select(id, RSS, df.residual, mean_expr, disp_fit, dispersion) %>%
    distinct() %>%
    as.data.frame()
  row.names(sigma_df) <- sigma_df$id
  sigma_df$id <- NULL
  sigma_df <- sigma_df[row.names(estimate_matrix), ]
  sigma_df$sigma <- sigma_df$RSS / sigma_df$df.residual
  sigma_df$sigma[!is.finite(sigma_df$sigma)] <- 1.0

  std_dev.unscaled <- stderr_matrix^2 / sigma_df$sigma

  print("estimates")
  print(head(estimate_matrix))

  print("std errs")
  print(head(stderr_matrix))

  print("\treporting final stats")
  coefs_for_shrinkage <- tibble(
    coefficients = estimate_matrix,
    stdev.unscaled = stderr_matrix,
    sigma = sigma_df$sigma,
    df.residual = sigma_df$df.residual,
    trend = sigma_df$mean_expr,
    est_dispersion = sigma_df$dispersion,
    disp_fit = sigma_df$disp_fit
  )

  return(coefs_for_shrinkage)
}

#' Compare Gene Expression Within State Graph
#'
#' This function compares gene expression within a state graph for a given cell count set (ccs).
#'
#' @param ccs A cell count set object.
#' @param perturbation_col The column name in the cell data set that contains perturbation information. Default is "perturbation".
#' @param control_ids A vector of control IDs. Default is c("Control").
#' @param nuisance_model_formula_str A string representing the nuisance model formula. Default is "0".
#' @param ambient_coeffs Coefficients for ambient noise. Default is NULL.
#' @param cell_groups A vector of cell groups to be analyzed. Default is NULL.
#' @param assembly_group The assembly group to be analyzed. Default is NULL.
#' @param state_graph A state graph object. Default is NULL.
#' @param perturbations A vector of perturbations to be analyzed. Default is NULL.
#' @param gene_ids A vector of gene IDs to be analyzed. Default is NULL.
#' @param group_nodes_by A parameter to group nodes by. Default is NULL.
#' @param log_fc_thresh Log fold change threshold. Default is 1.
#' @param abs_expr_thresh Absolute expression threshold. Default is 1e-3.
#' @param sig_thresh Significance threshold. Default is 0.05.
#' @param detection_min_samples Minimum number of pseudobulk samples required for a gene to be considered detected
#'   (interpreted per mode: overall for global; per-arm above background for by_background_count).
#' @param min_cells_per_pseudobulk Minimum number of cells per pseudobulk. Default is NULL.
#' @param cores Number of cores to use for parallel processing. Default is 1.
#' @param write_dir Directory to write output files. Default is NULL.
#' @param max_simultaneous_genes Maximum number of genes to analyze simultaneously. Default is NULL.
#'   Only the monocle fit uses it (see `fit_method`).
#' @param fit_method "closed_form" (default) fits `~ 0 + perturbation` directly when there is no nuisance
#'   term, over all of a cell group's genes at once (see `closed_form_state_coefficients()`); "monocle"
#'   always calls `monocle3::fit_models()` in blocks of `max_simultaneous_genes`. With a nuisance term the
#'   monocle fit is used either way.
#' @param batch_col Optional colData column holding each embryo's collection batch (e.g. "collection_batch").
#'   When given, each perturbation is fitted against the controls with a fixed batch term,
#'   `~ 0 + perturbation + <batch_col>` (closed form, `closed_form_batch_coefficients()`): its effect is
#'   estimated within the batches holding both the perturbation and controls, the zero-count likelihood
#'   reads only those batches' UMIs, and the table gains `n_shared_batches`, `umi_pert_shared` and
#'   `umi_ctrl_shared` (genes with none are marked untested by `annotate_empirical_fdr_model()`), and
#'   `n_pert_pb_shared` / `n_ctrl_pb_shared` (each group's embryos with cells of the type in those
#'   batches: the embryos the contrast rests on). Needs
#'   `fit_method = "closed_form"`, no nuisance term, and one perturbation per call. `NULL` (default): no
#'   batch term.
#' @param filter_mode Gene filtering strategy ("global" uses aggregate detection, "by_background_count" uses per-cell-type background rates).
#' @param perf_summary_path Optional path to a TSV where runtime and filtering diagnostics will be appended.
#' @param profile Whether to enable Rprof profiling for the DEG run.
#' @param profile_out Path for the Rprof output (default derived from write_dir when profile = TRUE).
#' @param ... Additional arguments.
#'
#' @return A data frame containing the comparison results.
#'
#' @examples
#' # Example usage:
#' compare_genes_within_state_graph(ccs, perturbation_col = "perturbation", control_ids = c("Control"))
#'
#' @export
compare_genes_within_state_graph <- function(ccs,
                                             perturbation_col = "perturbation",
                                             control_ids = c("Control"),
                                             nuisance_model_formula_str = "0",
                                             ambient_coeffs = NULL,
                                             cell_groups = NULL,
                                             assembly_group = NULL,
                                             state_graph = NULL,
                                             perturbations = NULL,
                                             group_nodes_by = NULL,
                                             log_fc_thresh = 1,
                                             abs_expr_thresh = 1e-3,
                                             sig_thresh = 0.05,
                                             detection_min_samples = 2,
                                             min_cells_per_pseudobulk = NULL,
                                             cores = 1,
                                             write_dir = NULL,
                                             max_simultaneous_genes = NULL,
                                             cv_threshold = 100,
                                             filter_mode = c("global", "by_background_count"),
                                             filter_only = FALSE,
                                             min_mean_expr = NULL,
                                             background_bottom_frac = 0.25,
                                             background_quantile_p = 0.99,
                                             background_count_floor = 2,
                                             alpha = 0.05,
                                             perf_summary_path = NULL,
                                             profile = FALSE,
                                             profile_out = NULL,
                                             fit_method = c("closed_form", "monocle"),
                                             batch_col = NULL,
                                             ...) {
  # to do make sure that ccs and state graph match
  # check if all nodes in the state graph exist in the cds

  # if (is.null(state_graph) == FALSE) {
  #
  # }
  filter_mode <- .match_filter_mode(filter_mode)
  fit_method <- match.arg(fit_method)
  if (!is.null(batch_col)) {
    if (fit_method != "closed_form" || stringr::str_replace_all(nuisance_model_formula_str, "~", "") != "0")
      stop("batch_col needs fit_method = \"closed_form\" and no nuisance term")
    if (!batch_col %in% colnames(colData(ccs@cds)))
      stop("batch_col: column '", batch_col, "' is not in the cells' colData")
    message("DEG fit with a collection batch term: ~ 0 + perturbation + ", batch_col)
  }
  perf_enabled <- is.null(perf_summary_path) == FALSE
  if (perf_enabled) {
    dir.create(dirname(perf_summary_path), recursive = TRUE, showWarnings = FALSE)
  }

  write_perf_rows <- function(...) invisible(NULL)
  if (perf_enabled) {
    write_perf_rows <- function(df) {
      utils::write.table(
        df,
        file = perf_summary_path,
        append = file.exists(perf_summary_path),
        sep = "\t",
        row.names = FALSE,
        col.names = !file.exists(perf_summary_path),
        quote = FALSE
      )
    }
  }

  if (is.null(ambient_coeffs)) {
    ambient_coeffs <- list(coefficients = NULL, stdev.unscaled = NULL)
  }

  elapsed_sec <- function(start_time) as.numeric((proc.time() - start_time)[3])
  run_start <- proc.time()

  if (profile) {
    if (is.null(profile_out)) {
      profile_out <- "platt_deg_profile.out"
      if (is.null(write_dir) == FALSE) {
        profile_out <- file.path(write_dir, profile_out)
      }
    }
    dir.create(dirname(profile_out), recursive = TRUE, showWarnings = FALSE)
    Rprof(profile_out)
    on.exit({
      Rprof(NULL)
      summary_path <- paste0(profile_out, ".summary.txt")
      summary_lines <- tryCatch(
        utils::capture.output(utils::summaryRprof(profile_out)),
        error = function(e) paste("Failed to summarize profile:", e$message)
      )
      writeLines(summary_lines, con = summary_path)
    }, add = TRUE)
  }

  expts <- unique(colData(ccs)$expt)

  pseudobulk_timer <- proc.time()
  pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, cell_agg_fun = "sum")
  pseudobulk_time <- elapsed_sec(pseudobulk_timer)
  message(sprintf("constructed pseudobulks in %.2fs across %d samples", pseudobulk_time, ncol(pb_cds)))
  colData(pb_cds)$Size_Factor <- colData(pb_cds)$num_cells_in_group
  perturbation_labels <- colData(pb_cds)[[perturbation_col]]

  # Once we pseudobulks, we are going to overwrite the provided control ids with "Control"
  # pb_cds = hooke:::add_covariate(ccs, pb_cds, perturbation_col)
  colData(pb_cds)[["perturbation"]] <- perturbation_labels
  colData(pb_cds)[["perturbation"]] <- ifelse(colData(pb_cds)$perturbation %in% control_ids,
    "Control", colData(pb_cds)$perturbation
  )
  perturbation_labels <- colData(pb_cds)[["perturbation"]]

  # to do: if we want to run it by assembly group, must provide a state graph
  if (is.null(assembly_group) == FALSE & is.null(state_graph) == FALSE) {
    pb_cds <- hooke:::add_covariate(ccs, pb_cds, "assembly_group")
    pb_cds <- pb_cds[, colData(pb_cds)$assembly_group == assembly_group]

    if (is(state_graph, "igraph")) {
      state_graph <- igraph::as_data_frame(state_graph)
    }
    state_graph <- state_graph %>% filter(assembly_group == assembly_group)
  }

  # If the user provided a set of perturbations, subset the pseudobulk CDS to include just them and the controls
  if (!is.null(perturbations)) {
    perturbations <- setdiff(perturbations, "Control")
    pb_cds <- pb_cds[, colData(pb_cds)[["perturbation"]] %in% c("Control", perturbations)]
  } else { # otherwise, grab the perturbation ids from the CDS and process them all
    perturbations <- unique(colData(pb_cds)[["perturbation"]])
    print(paste("pre-filter controls:", "Control"))
    print(paste("pre-filter", perturbations))
    perturbations <- setdiff(perturbations, "Control")
    print(paste("post-filter", perturbations))
  }

  # subset to genes that are expressed over a certain min value
  filter_timer <- proc.time()
  expr_over_thresh <- normalized_counts(pb_cds, "size_only", pseudocount = 0)
  counts_mat <- counts(pb_cds)
  library_sizes <- Matrix::colSums(counts_mat)
  detection_mat <- Matrix::Matrix(counts_mat > 0, sparse = TRUE)

  gene_selection <- select_genes_for_deg(
    expr_over_thresh = expr_over_thresh,
    detection_mat = detection_mat,
    perturbation_labels = colData(pb_cds)[["perturbation"]],
    detection_min_samples = detection_min_samples,
    filter_mode = filter_mode,
    min_mean_expr = min_mean_expr,
    cell_types = colData(pb_cds)[["cell_group"]],
    counts_mat = counts_mat,
    library_sizes = library_sizes,
    background_bottom_frac = background_bottom_frac,
    background_quantile_p = background_quantile_p,
    background_count_floor = background_count_floor
  )
  genes_to_test <- gene_selection$genes_to_test
  background_rates <- if (filter_mode == "by_background_count") gene_selection$background_rates else NULL
  if (filter_mode != "by_background_count") {
    pb_cds <- pb_cds[genes_to_test, ]
  }
  filter_time <- elapsed_sec(filter_timer)
  filter_fraction <- 1 - (gene_selection$stats$n_genes_tested / max(1, gene_selection$stats$n_genes_total))
  message(sprintf(
    "prefilter (%s): %d -> %d genes (removed %.1f%%); all-zero ctrl+perturb: %d",
    filter_mode,
    gene_selection$stats$n_genes_total,
    gene_selection$stats$n_genes_tested,
    filter_fraction * 100,
    gene_selection$stats$n_genes_all_zero_both
  ))
  if (length(genes_to_test) == 0) {
    warning("No genes passed the filtering criteria; returning empty result.")
    if (perf_enabled) {
      perf_row <- data.frame(
        scope = "run",
        cell_group = NA_character_,
        n_genes_total = gene_selection$stats$n_genes_total,
        n_genes_tested = 0,
        fraction_removed_by_filter = 1,
        n_genes_all_zero_both = gene_selection$stats$n_genes_all_zero_both,
        n_genes_zero_ctrl = gene_selection$stats$n_genes_zero_ctrl,
        n_genes_zero_perturb = gene_selection$stats$n_genes_zero_perturb,
        n_genes_excluded_by_background_counts = gene_selection$stats$n_genes_excluded_by_background_counts,
        n_pseudobulks_total = ncol(detection_mat),
        n_pseudobulks_ctrl = sum(colData(pb_cds)[["perturbation"]] == "Control"),
        n_pseudobulks_perturb = sum(colData(pb_cds)[["perturbation"]] != "Control"),
        n_models_total = 0,
        n_models_non_fail = 0,
        runtime_total = elapsed_sec(run_start),
        runtime_pseudobulk = pseudobulk_time,
        runtime_filter = filter_time,
        runtime_model = 0,
        runtime_write = 0,
        filter_mode = filter_mode,
        condition_min_samples_detected = detection_min_samples,
        timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE),
        perf_failure_reason = "no_genes_after_filter",
        min_mean_expr = ifelse(is.null(min_mean_expr), NA_real_, min_mean_expr),
        background_bottom_frac = ifelse(filter_mode == "by_background_count", background_bottom_frac, NA_real_),
        background_min_samples_over_threshold = ifelse(filter_mode == "by_background_count", detection_min_samples, NA_real_),
        background_rate_q25 = gene_selection$stats$background_rate_q25,
        background_rate_median = gene_selection$stats$background_rate_median,
        background_rate_q75 = gene_selection$stats$background_rate_q75,
        background_lambda_q25 = gene_selection$stats$background_lambda_q25,
        background_lambda_median = gene_selection$stats$background_lambda_median,
        background_lambda_q75 = gene_selection$stats$background_lambda_q75,
        background_quantile_p = gene_selection$stats$background_quantile_p,
        background_count_floor = gene_selection$stats$background_count_floor,
        alpha = alpha,
        n_degs_sig = NA_real_,
        n_degs_sig_up = NA_real_,
        n_degs_sig_down = NA_real_,
        n_padj_le_0_01 = NA_real_,
        n_padj_le_0_05 = NA_real_,
        n_padj_le_0_10 = NA_real_,
        filter_only = FALSE,
        stringsAsFactors = FALSE
      )
      write_perf_rows(perf_row)
    }
    return(NULL)
  }



  # # Collect background estimate
  # pb_ambient = fit_models(pb_cds,
  #                         model_formula_str="~ 1",
  #                         cores=cores)
  # ambient_coeffs = collect_coefficients_for_shrinkage(pb_cds, pb_ambient, abs_expr_thresh, term_to_keep = "(Intercept)")


  if (is.null(cell_groups)) {
    cell_groups <- rownames(counts(ccs))
  }

  # if (is.null(ambient_coeffs)){
  #   ambient_estimate_matrix = NULL
  #   ambient_stderr_matrix =  NULL
  # } else {
  #   ambient_estimate_matrix = ambient_coeffs$coefficients
  #   ambient_stderr_matrix = ambient_coeffs$stdev.unscaled
  # }

  if (is.null(write_dir) == FALSE) {
    if (!file.exists(write_dir)) {
      dir.create(write_dir)
    }
  }

  model_time <- 0
  runtime_write <- 0
  perf_rows <- data.frame()

  make_perf_stub <- function(cell_group) {
    scalar_or_na <- function(x) {
      if (is.null(x) || length(x) == 0) {
        return(NA_real_)
      }
      x[1]
    }
    data.frame(
      scope = "cell_group",
      cell_group = cell_group,
      k = NA_real_,
      n_genes_total = NA_real_,
      n_genes_tested = NA_real_,
      fraction_removed_by_filter = NA_real_,
      n_genes_all_zero_both = NA_real_,
      n_genes_zero_ctrl = NA_real_,
      n_genes_zero_perturb = NA_real_,
      n_genes_excluded_by_background_counts = NA_real_,
      n_genes_dropped_both_lt_k = NA_real_,
      n_genes_dropped_below_mean = NA_real_,
      n_genes_detect_control_ge1 = NA_real_,
      n_genes_detect_control_ge2 = NA_real_,
      n_genes_detect_control_ge3 = NA_real_,
      n_genes_detect_perturb_ge1 = NA_real_,
      n_genes_detect_perturb_ge2 = NA_real_,
      n_genes_detect_perturb_ge3 = NA_real_,
      n_pseudobulks_total = NA_real_,
      n_pseudobulks_ctrl = NA_real_,
      n_pseudobulks_perturb = NA_real_,
      runtime_total = NA_real_,
      runtime_pseudobulk = NA_real_,
      runtime_filter = NA_real_,
      runtime_model = NA_real_,
      runtime_write = NA_real_,
      filter_mode = filter_mode,
      condition_min_samples_detected = scalar_or_na(detection_min_samples),
      min_mean_expr = scalar_or_na(min_mean_expr),
      background_bottom_frac = ifelse(filter_mode == "by_background_count", scalar_or_na(background_bottom_frac), NA_real_),
      background_min_samples_over_threshold = ifelse(filter_mode == "by_background_count", scalar_or_na(detection_min_samples), NA_real_),
      background_rate_q25 = NA_real_,
      background_rate_median = NA_real_,
      background_rate_q75 = NA_real_,
      background_lambda_q25 = NA_real_,
      background_lambda_median = NA_real_,
      background_lambda_q75 = NA_real_,
      background_quantile_p = NA_real_,
      background_count_floor = NA_real_,
      alpha = scalar_or_na(alpha),
      n_degs_sig = NA_real_,
      n_degs_sig_up = NA_real_,
      n_degs_sig_down = NA_real_,
      n_padj_le_0_01 = NA_real_,
      n_padj_le_0_05 = NA_real_,
      n_padj_le_0_10 = NA_real_,
      n_models_total = NA_real_,
      n_models_non_fail = NA_real_,
      perf_failure_reason = NA_character_,
      filter_only = FALSE,
      timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE),
      stringsAsFactors = FALSE
    )
  }

  if (!filter_only) {
    model_timer <- proc.time()
    df <- data.frame(cell_group = cell_groups) %>%
      mutate(genes_within_cell_group = purrr::map(
        .f = function(cell_group) {
          tryCatch(
            compare_gene_expression_within_node(
              cell_group = cell_group,
              pb_cds = pb_cds,
              ccs = ccs,
              control_ids = c("Control"),
              perturbation_ids = perturbations,
              filter_mode = filter_mode,
              ambient_estimate_matrix = ambient_coeffs$coefficients,
              ambient_stderr_matrix = ambient_coeffs$stdev.unscaled,
              cores = cores,
              max_simultaneous_genes = max_simultaneous_genes,
              fit_method = fit_method,
              nuisance_model_formula_str = nuisance_model_formula_str,
              batch_col = batch_col,
              min_cells_per_pseudobulk = min_cells_per_pseudobulk,
              write_dir = write_dir,
              cv_threshold = cv_threshold,
              abs_expr_thresh = abs_expr_thresh,
              return_perf = perf_enabled,
              alpha = alpha,
              background_rates = if (filter_mode == "by_background_count") background_rates else NULL,
              background_quantile_p = if (filter_mode == "by_background_count") background_quantile_p else NA_real_,
              background_count_floor = if (filter_mode == "by_background_count") background_count_floor else NA_real_,
              background_bottom_frac = if (filter_mode == "by_background_count") background_bottom_frac else NA_real_,
              detection_min_samples = detection_min_samples
            ),
            error = function(e) {
              message(sprintf("perf logging: cell_group %s failed: %s", cell_group, e$message))
              list(result = NULL, perf = make_perf_stub(cell_group))
            }
          )
        },
        .x = cell_group
      ))
    model_time <- elapsed_sec(model_timer)
    message(sprintf("modeling and contrasts completed in %.2fs", model_time))

    if (perf_enabled) {
      perf_rows <- purrr::map_dfr(df$genes_within_cell_group, function(res) {
        if (is.list(res) && !is.null(res$perf)) {
          return(res$perf)
        } else {
          return(NULL)
        }
      })

      df$genes_within_cell_group <- purrr::map(df$genes_within_cell_group, function(res) {
        if (is.list(res) && "result" %in% names(res)) {
          return(res$result)
        }
        res
      })

      runtime_write <- if ("runtime_write" %in% colnames(perf_rows)) sum(perf_rows$runtime_write, na.rm = TRUE) else 0
    }
  } else {
    df <- data.frame()
  }

  if (perf_enabled) {
    scalar_or_na <- function(x) {
      if (is.null(x) || length(x) == 0) {
        return(NA_real_)
      }
      x
    }

    n_degs_sig_sum <- if (nrow(perf_rows) > 0 && "n_degs_sig" %in% colnames(perf_rows)) sum(perf_rows$n_degs_sig, na.rm = TRUE) else NA_real_
    n_degs_sig_up_sum <- if (nrow(perf_rows) > 0 && "n_degs_sig_up" %in% colnames(perf_rows)) sum(perf_rows$n_degs_sig_up, na.rm = TRUE) else NA_real_
    n_degs_sig_down_sum <- if (nrow(perf_rows) > 0 && "n_degs_sig_down" %in% colnames(perf_rows)) sum(perf_rows$n_degs_sig_down, na.rm = TRUE) else NA_real_
    n_models_total_sum <- if (nrow(perf_rows) > 0 && "n_models_total" %in% colnames(perf_rows)) sum(perf_rows$n_models_total, na.rm = TRUE) else NA_real_
    n_models_non_fail_sum <- if (nrow(perf_rows) > 0 && "n_models_non_fail" %in% colnames(perf_rows)) sum(perf_rows$n_models_non_fail, na.rm = TRUE) else NA_real_

    run_row <- data.frame(
      scope = "run",
      cell_group = NA_character_,
      n_genes_total = gene_selection$stats$n_genes_total,
      n_genes_tested = gene_selection$stats$n_genes_tested,
      runtime_model = model_time,
      filter_mode = filter_mode,
      alpha = alpha,
      n_degs_sig = n_degs_sig_sum,
      n_degs_sig_up = n_degs_sig_up_sum,
      n_degs_sig_down = n_degs_sig_down_sum,
      n_models_total = n_models_total_sum,
      n_models_non_fail = n_models_non_fail_sum,
      perf_failure_reason = NA_character_,
      filter_only = filter_only,
      timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE),
      stringsAsFactors = FALSE
    )

    perf_out <- run_row
    if (nrow(perf_rows) > 0) {
      perf_rows$k <- NA_real_
      perf_rows$filter_only <- FALSE
      perf_out <- dplyr::bind_rows(perf_out, perf_rows)
    }
    write_perf_rows(perf_out)
  }

  return(df)
}

#' Compare Gene Expression Within Node
#'
#' This function compares gene expression within a specified cell group,
#' fitting models per cell group and computing contrasts for perturbations
#' against controls. It can also compare perturbations to ambient RNA levels
#' if provided.
#'
#' @param cell_group Character. The cell group to analyze.
#' @param ccs Data frame or matrix. Cell cycle scores.
#' @param pb_cds CellDataSet. The pseudobulk cell dataset.
#' @param control_ids Character vector. IDs of control samples.
#' @param perturbation_ids Character vector. IDs of perturbation samples.
#' @param ambient_estimate_matrix Matrix. Ambient RNA estimate matrix.
#' @param ambient_stderr_matrix Matrix. Ambient RNA standard error matrix.
#' @param nuisance_model_formula_str Character. Formula string for nuisance model.
#' @param state_term Character. The term in colData to use for state.
#' @param log_fc_thresh Numeric. Log fold change threshold.
#' @param abs_expr_thresh Numeric. Absolute expression threshold.
#' @param sig_thresh Numeric. Significance threshold.
#' @param min_cells_per_pseudobulk Integer. Minimum cells per pseudobulk.
#' @param exclude_results_below_ambient Logical. Whether to exclude results below ambient RNA levels.
#' @param expected_effect_mode_interval Numeric vector. Interval for expected effect mode.
#' @param write_dir Character. Directory to write output files.
#' @param cores Integer. Number of cores to use for parallel processing.
#' @param max_simultaneous_genes Integer. Maximum number of genes to process simultaneously (monocle fit only).
#' @param fit_method "closed_form" (default) or "monocle". With no nuisance term the model is
#'   `~ 0 + perturbation`, whose quasi-Poisson fit has a closed form (`closed_form_state_coefficients()`):
#'   one call over all of the cell group's genes, so the dispersion trend is fitted once over all of them.
#'   "monocle" fits each gene with `monocle3::fit_models()` in blocks of `max_simultaneous_genes`, with a
#'   trend per block. With a nuisance term (e.g. a time spline) there is no closed form and the monocle
#'   fit is used either way.
#' @param batch_col Optional colData column of the pseudobulks holding each one's collection batch; see
#'   `compare_genes_within_state_graph()`. Needs one perturbation and the closed-form fit.
#' @param return_perf Logical. Whether to return performance diagnostics alongside results.
#'
#' @return A data frame with perturbation effects, or NULL if write_dir is specified.
#'
#' @examples
#' compare_gene_expression_within_node(
#'   cell_group = "group1",
#'   ccs = ccs_data,
#'   pb_cds = pb_cds_data,
#'   control_ids = c("ctrl1", "ctrl2"),
#'   perturbation_ids = c("pert1", "pert2"),
#'   write_dir = "output"
#' )
#'
#' @importFrom assertthat assert_that
#' @importFrom dplyr select group_by summarize mutate filter left_join
#' @importFrom tibble tibble
#' @importFrom monocle3 aggregate_gene_expression
#' @importFrom Matrix colSums rowSums
#' @importFrom stringr str_replace_all
#' @importFrom purrr map possibly
#' @importFrom tidyr unnest nest
#' @importFrom utils write.csv
#' @export
compare_gene_expression_within_node <- function(cell_group,
                                                ccs,
                                                pb_cds,
                                                control_ids,
                                                perturbation_ids,
                                                filter_mode = NA_character_,
                                                ambient_estimate_matrix = NULL,
                                                ambient_stderr_matrix = NULL,
                                                nuisance_model_formula_str = "0",
                                                state_term = "cell_group",
                                                log_fc_thresh = 1,
                                                abs_expr_thresh = 1e-3,
                                                sig_thresh = 0.05,
                                                min_cells_per_pseudobulk = NULL,
                                                exclude_results_below_ambient = TRUE,
                                                expected_effect_mode_interval = c(-10, 10),
                                                write_dir = NULL,
                                                cores = 1,
                                                max_simultaneous_genes = NULL,
                                                fit_method = c("closed_form", "monocle"),
                                                batch_col = NULL,
                                                cv_threshold = NULL,
                                                return_perf = FALSE,
                                                alpha = 0.05,
                                                background_rates = NULL,
                                                background_bottom_frac = NA_real_,
                                                background_quantile_p = NA_real_,
                                                background_count_floor = NA_real_,
                                                detection_min_samples = 1) {
  fit_method <- match.arg(fit_method)
  # now fit models per cell group
  elapsed_sec <- function(start_time) as.numeric((proc.time() - start_time)[3])
  cg_start <- proc.time()

  cg_pb_cds <- pb_cds[, colData(pb_cds)[[state_term]] == cell_group]

  assertthat::assert_that(is.na(cell_group) == FALSE)

  # Set the factor levels to include all provided controls and all provided
  # perturbation ids so we get coefficient entries for all of them, even if no cells are present in some groups
  colData(cg_pb_cds)$perturbation <- factor(colData(cg_pb_cds)$perturbation, levels = c(control_ids, perturbation_ids))

  n_ctrl_pbs <- sum(colData(cg_pb_cds)$perturbation %in% control_ids)
  n_perturb_pbs <- sum(!(colData(cg_pb_cds)$perturbation %in% control_ids))
  message(sprintf("\t%s pseudobulks by arm: control=%d, perturb=%d", cell_group, n_ctrl_pbs, n_perturb_pbs))
  make_missing_arm_perf <- function(reason) {
    tibble::tibble(
      scope = "cell_group",
      cell_group = cell_group,
      k = NA_real_,
      n_genes_total = NA_real_,
      n_genes_tested = NA_real_,
      fraction_removed_by_filter = NA_real_,
      n_genes_all_zero_both = NA_real_,
      n_genes_zero_ctrl = NA_real_,
      n_genes_zero_perturb = NA_real_,
      n_genes_dropped_both_lt_k = NA_real_,
      n_genes_dropped_below_mean = NA_real_,
      n_genes_detect_control_ge1 = NA_real_,
      n_genes_detect_control_ge2 = NA_real_,
      n_genes_detect_control_ge3 = NA_real_,
      n_genes_detect_perturb_ge1 = NA_real_,
      n_genes_detect_perturb_ge2 = NA_real_,
      n_genes_detect_perturb_ge3 = NA_real_,
      n_degs_sig = NA_real_,
      n_degs_sig_up = NA_real_,
      n_degs_sig_down = NA_real_,
      n_padj_le_0_01 = NA_real_,
      n_padj_le_0_05 = NA_real_,
      n_padj_le_0_10 = NA_real_,
      alpha = alpha,
      n_pseudobulks_total = ncol(cg_pb_cds),
      n_pseudobulks_ctrl = n_ctrl_pbs,
      n_pseudobulks_perturb = n_perturb_pbs,
      n_models_total = 0,
      n_models_non_fail = 0,
      perf_failure_reason = reason,
      runtime_total = elapsed_sec(cg_start),
      runtime_pseudobulk = NA_real_,
      runtime_filter = NA_real_,
      runtime_model = 0,
      runtime_write = 0,
      filter_mode = filter_mode,
      condition_min_samples_detected = NA_real_,
      min_mean_expr = NA_real_,
      filter_only = FALSE,
      timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE)
    )
  }

  if (n_ctrl_pbs == 0 || n_perturb_pbs == 0) {
    warning(sprintf("%s: missing pseudobulks in one arm (control=%d, perturb=%d); skipping models.", cell_group, n_ctrl_pbs, n_perturb_pbs))
    if (return_perf) {
      return(list(result = NULL, perf = make_missing_arm_perf("missing_control_or_perturb_pseudobulk")))
    }
    return(NULL)
  }

  # if (is.null(min_cells_per_pseudobulk)){
  perturb_sf_summary <- colData(cg_pb_cds) %>%
    as.data.frame() %>%
    dplyr::select(perturbation, Size_Factor) %>%
    dplyr::group_by(perturbation) %>%
    dplyr::summarize(mean_log_sf = mean(log(Size_Factor)))

  mean_ctrl_sf <- perturb_sf_summary %>%
    dplyr::filter(perturbation %in% control_ids) %>%
    dplyr::pull(mean_log_sf) %>%
    mean()

  perturb_sf_summary <- perturb_sf_summary %>% mutate(ctrl_log_sf = mean_ctrl_sf)

  pb_group_by_term <- tibble::tibble(
    pb_id = row.names(colData(cg_pb_cds)),
    pb_group = colData(cg_pb_cds)$perturbation
  )

  mean_expr_mat <- monocle3::aggregate_gene_expression(cg_pb_cds,
    cell_group_df = pb_group_by_term,
    norm_method = "size_only",
    pseudocount = 0,
    scale_agg_values = FALSE
  )

  # if (is.null(ambient_estimate_matrix) == FALSE){
  #   mean_expr_mat = log(mean_expr_mat)
  #   above_ambient = mean_expr_mat > ambient_estimate_matrix[row.names(mean_expr_mat),1]
  #   above_ambient_genes = Matrix::rowSums(above_ambient) > 0
  # }

  detected_genes <- Matrix::colSums(counts(cg_pb_cds) > 0)
  detected_genes <- as.data.frame(detected_genes)
  detected_genes$perturbation <- colData(cg_pb_cds)$perturbation
  detected_genes <- detected_genes %>%
    dplyr::group_by(perturbation) %>%
    dplyr::summarize(detected_genes = mean(detected_genes))

  mean_ctrl_detected_genes <- detected_genes %>%
    dplyr::filter(perturbation %in% control_ids) %>%
    dplyr::pull(detected_genes) %>%
    mean()

  detected_genes <- detected_genes %>% mutate(ctrl_detected_genes = mean_ctrl_detected_genes)

  perturb_sf_summary <- perturb_sf_summary %>% left_join(detected_genes)

  detection_mat <- Matrix::Matrix(counts(cg_pb_cds) > 0, sparse = TRUE)
  ctrl_mask <- colData(cg_pb_cds)$perturbation %in% control_ids
  perturb_mask <- !ctrl_mask
  message(sprintf("\t%s pseudobulks by arm: control=%d, perturb=%d", cell_group, sum(ctrl_mask), sum(perturb_mask)))
  if (sum(ctrl_mask) == 0 || sum(perturb_mask) == 0) {
    warning(sprintf("%s: missing pseudobulks in one arm (control=%d, perturb=%d); skipping models.", cell_group, sum(ctrl_mask), sum(perturb_mask)))
    if (return_perf) {
      return(list(result = NULL, perf = make_missing_arm_perf("missing_control_or_perturb_pseudobulk")))
    }
    return(NULL)
  }
  n_genes_all_zero_both <- sum(
    Matrix::rowSums(detection_mat[, ctrl_mask, drop = FALSE]) == 0 &
      Matrix::rowSums(detection_mat[, perturb_mask, drop = FALSE]) == 0
  )

  nz_genes <- Matrix::rowSums(counts(cg_pb_cds)) > 0
  cg_pb_cds <- cg_pb_cds[nz_genes, ]
  n_genes_total <- length(nz_genes)
  n_genes_after_nz <- sum(nz_genes)
  n_genes_excluded_by_background_counts <- NA_real_
  message(sprintf(
    "\t%s: dropped %d/%d genes with zero counts (all-zero ctrl+perturb: %d)",
    cell_group,
    n_genes_total - n_genes_after_nz,
    n_genes_total,
    n_genes_all_zero_both
  ))

  # Optional background filter (exclude-from-testing only)
  if (!is.null(background_rates)) {
    counts_bg <- counts(cg_pb_cds)
    lib_sizes_bg <- Matrix::colSums(counts_bg)
    rate_vec <- background_rates[rownames(cg_pb_cds)]
    rate_vec[!is.finite(rate_vec)] <- 0
    ctrl_counts_bg <- count_above_background_counts(
      counts_mat = counts_bg,
      background_rates = rate_vec,
      library_sizes = lib_sizes_bg,
      idx = which(ctrl_mask),
      quantile_p = background_quantile_p,
      count_floor = background_count_floor
    )
    pert_counts_bg <- count_above_background_counts(
      counts_mat = counts_bg,
      background_rates = rate_vec,
      library_sizes = lib_sizes_bg,
      idx = which(perturb_mask),
      quantile_p = background_quantile_p,
      count_floor = background_count_floor
    )
    keep_bg <- (ctrl_counts_bg >= detection_min_samples) | (pert_counts_bg >= detection_min_samples)
    message(sprintf("\t%s: background keep %d/%d genes (K=%d)", cell_group, sum(keep_bg), length(keep_bg), detection_min_samples))
    if (!any(keep_bg)) {
      warning(sprintf("%s: background (counts) filter removed all genes; skipping.", cell_group))
      if (return_perf) {
        return(list(result = NULL, perf = make_missing_arm_perf("all_genes_filtered_by_background_count")))}
      return(NULL)
    }
    n_genes_excluded_by_background_counts <- n_genes_after_nz - sum(keep_bg)
    cg_pb_cds <- cg_pb_cds[keep_bg, ]
  }

  message(paste0("fitting ", nrow(cg_pb_cds), " regression models for ", cell_group))

  colData(cg_pb_cds)$Size_Factor <- colData(cg_pb_cds)$num_cells_in_group

  full_model_str <- paste0("~ 0 + perturbation")
  nuisance_model_formula_str <- stringr::str_replace_all(nuisance_model_formula_str, "~", "")

  if (nuisance_model_formula_str != "0") {
    full_model_str <- paste0(full_model_str, " + ", nuisance_model_formula_str)
  }

  model_timer <- proc.time()
  n_models_total <- 0
  n_models_non_fail <- 0
  message(paste0("\tregressing with formula ", full_model_str))
  batch_parts <- NULL
  if (!is.null(batch_col)) {
    if (fit_method != "closed_form" || nuisance_model_formula_str != "0")
      stop("batch_col needs fit_method = \"closed_form\" and no nuisance term")
    if (length(control_ids) != 1)
      stop("batch_col: expected one (relabelled) control level, got ", paste(control_ids, collapse = "/"))
    batch_parts <- .contrast_batch_parts(cg_pb_cds, "perturbation", batch_col, control_ids)
    if (is.null(batch_parts))
      stop("batch_col: expected ", control_ids, " + one perturbation in ", cell_group, ", got ",
           paste(levels(factor(colData(cg_pb_cds)$perturbation)), collapse = "/"))
    message("\tcollection batch term: ", length(batch_parts$shared), " batch(es) hold both ", batch_parts$oth,
            " and ", control_ids, " (", paste(batch_parts$shared, collapse = ", "), ")")
  }
  if (fit_method == "closed_form" && nuisance_model_formula_str == "0") {
    # ~ 0 + perturbation alone: the closed form of the same quasi-Poisson fit, over all genes at once
    # (see closed_form_state_coefficients). Levels with no pseudobulks here get no column, as in
    # fit_models, which drops their aliased coefficient. With batch_col, ~ 0 + perturbation + batch
    # (closed_form_batch_coefficients).
    message("\tclosed-form fit over all ", nrow(cg_pb_cds), " genes")
    cf <- closed_form_state_coefficients(cg_pb_cds, term = "perturbation", abs_expr_thresh = abs_expr_thresh,
                                         batch_col = batch_col, control_level = control_ids[1])
    gene_ids <- rownames(cf$coefficients)
    pb_coeffs <- list(
      coefficients = cf$coefficients,
      stdev.unscaled = cf$stdev.unscaled,
      sigma = stats::setNames(cf$sigma, gene_ids),
      df.residual = stats::setNames(cf$df.residual, gene_ids),
      trend = stats::setNames(cf$trend, gene_ids),
      est_dispersion = stats::setNames(cf$est_dispersion, gene_ids),
      disp_fit = stats::setNames(cf$disp_fit, gene_ids)
    )
    rm(cf)
    n_models_total <- nrow(cg_pb_cds)
    n_models_non_fail <- nrow(cg_pb_cds)
  } else {
    if (is.null(max_simultaneous_genes)) {
      max_simultaneous_genes <- nrow(cg_pb_cds)
    }
    message(paste0("\tUsing max_simultaneous_genes = ", max_simultaneous_genes))

    # fit_model_blocks = ceiling(rcg_pb_cds) / max_simultaneous_genes)
    # print (ceiling(seq_along(row.names(cg_pb_cds))/max_simultaneous_genes))

    gene_blocks <- split(row.names(cg_pb_cds), ceiling(seq_along(row.names(cg_pb_cds)) / max_simultaneous_genes))
    # print (head(gene_blocks))
    print("levels for contrast:")
    print(levels(colData(cg_pb_cds)$perturbation))

    model_statuses <- list()
    coeffs_for_blocks <- lapply(gene_blocks, function(gb) {
      gb <- unlist(gb)
      # print (gb)
      gb_cds <- cg_pb_cds[gb, ]
      # print (gb_cds)
      pb_group_models <- fit_models(gb_cds,
        model_formula_str = full_model_str,
        cores = cores
      ) %>% dplyr::select(gene_short_name, id, model, model_summary, status)

      n_models_total <<- n_models_total + nrow(pb_group_models)
      n_models_non_fail <<- n_models_non_fail + sum(pb_group_models$status != "FAIL", na.rm = TRUE)
      model_statuses[[length(model_statuses) + 1]] <<- pb_group_models$status
    
      # pb_coeffs = collect_coefficients_for_limma(cg_pb_cds, pb_group_models, abs_expr_thresh) #coefficient_table(pb_group_models) %>%

      message("\tcollecting coefficients")

      pb_coeffs <- collect_coefficients_for_shrinkage(gb_cds, pb_group_models, abs_expr_thresh, term_to_keep = "perturbation") # coefficient_table(pb_group_models) %>%

      # Ensure gene ids are preserved as rownames for downstream joins/contrasts
      if (length(gb) == nrow(pb_coeffs$coefficients)) {
        rownames(pb_coeffs$coefficients) <- gb
        rownames(pb_coeffs$stdev.unscaled) <- gb
        names(pb_coeffs$sigma) <- gb
        names(pb_coeffs$df.residual) <- gb
        names(pb_coeffs$trend) <- gb
        names(pb_coeffs$est_dispersion) <- gb
        names(pb_coeffs$disp_fit) <- gb
      }

      rm(pb_group_models) # DO NOT REMOVE. This is important for keeping the memory footprint of this analysis light.
      gc()

      return(pb_coeffs)
    })

    if (length(model_statuses) > 0) {
      status_vec <- unlist(model_statuses, use.names = FALSE)
      status_tab <- table(status_vec, useNA = "ifany")
      msg <- paste(paste(names(status_tab), status_tab, sep = "="), collapse = "; ")
      message(sprintf("\tmodel status counts for %s: %s", cell_group, msg))
    }

    pb_coeffs <- list()
    pb_coeffs$coefficients <- do.call(rbind, lapply(coeffs_for_blocks, function(b) {
      b$coefficients
    }))
    pb_coeffs$stdev.unscaled <- do.call(rbind, lapply(coeffs_for_blocks, function(b) {
      b$stdev.unscaled
    }))
    # pb_coeffs$sigma = do.call(rbind, lapply(coeffs_for_blocks, function(b){b$sigma}))
    pb_coeffs$sigma <- do.call(c, lapply(coeffs_for_blocks, function(b) {
      b$sigma
    }))
    pb_coeffs$df.residual <- do.call(c, lapply(coeffs_for_blocks, function(b) {
      b$df.residual
    }))
    pb_coeffs$trend <- do.call(c, lapply(coeffs_for_blocks, function(b) {
      b$trend
    }))
    pb_coeffs$est_dispersion <- do.call(c, lapply(coeffs_for_blocks, function(b) {
      b$est_dispersion
    }))
    pb_coeffs$disp_fit <- do.call(c, lapply(coeffs_for_blocks, function(b) {
      b$disp_fit
    }))

    # Ensure rownames are present for downstream contrasts
    if (is.null(rownames(pb_coeffs$coefficients)) || any(is.na(rownames(pb_coeffs$coefficients)))) {
      rownames(pb_coeffs$coefficients) <- rownames(cg_pb_cds)
    }
    if (is.null(rownames(pb_coeffs$stdev.unscaled)) || any(is.na(rownames(pb_coeffs$stdev.unscaled)))) {
      rownames(pb_coeffs$stdev.unscaled) <- rownames(cg_pb_cds)
    }
  }

  assertthat::assert_that(nrow(pb_coeffs$coefficients) == nrow(cg_pb_cds))
  model_time <- elapsed_sec(model_timer)

  # estimates_for_controls = Matrix::rowSums(pb_coeffs$coefficients[,control_ids, drop=F])
  # stderrs_for_controls = sqrt(Matrix::rowSums(pb_coeffs$stdev.unscaled[,control_ids, drop=F]^2))

  # perturbation_ids = setdiff(colnames(estimate_matrix))
  cell_perturbations <- tidyr::tibble(term = unique(perturbation_ids))

  cell_perturbations <- left_join(cell_perturbations, perturb_sf_summary, by = c("term" = "perturbation"))

  # UMIs per gene and perturbation from the cells themselves, for genes with no counts in one group
  # (contrast_helper scores those from the count likelihood). Never fatal: without them those genes keep
  # ashr's lfsr from the half-count standard error.
  # With a batch term, only the batches holding both groups (the effect is estimated from those alone); none
  # shared: no UMIs, so no zero-count scoring and the centring keeps its previous rule (all genes are untested).
  raw_umis <- tryCatch({
    if (is.null(batch_parts)) .raw_umis_by_perturbation(ccs, cg_pb_cds)
    else if (length(batch_parts$shared)) .raw_umis_by_perturbation(ccs, cg_pb_cds[, batch_parts$bt %in% batch_parts$shared])
    else NULL
  }, error = function(e) {
    warning(sprintf("%s: raw UMI totals unavailable (%s); zero-count genes keep the half-count lfsr", cell_group, conditionMessage(e)), call. = FALSE)
    NULL
  })
  if (!is.null(batch_parts) && length(batch_parts$shared) && is.null(raw_umis))
    stop(sprintf("%s: collection batch term needs the shared batches' UMIs, which are unavailable", cell_group))

  message(paste("\tcomputing contrasts for", unique(perturbation_ids)))
  cell_perturbations <- cell_perturbations %>%
    mutate(perturb_effects = purrr::map(
      term,
      ~{
        res <- purrr::safely(contrast_helper)(
          state_1 = .x,
          state_2 = control_ids,
          PEM = pb_coeffs$coefficients,
          PSEM = pb_coeffs$stdev.unscaled,
          n = dim(cg_pb_cds)[2],
          prefix = "perturb_to_ctrl",
          ash.control = list(mode = expected_effect_mode_interval),
          cv_threshold = cv_threshold,
          abs_expr_thresh = abs_expr_thresh,
          disp = pb_coeffs$disp_fit,
          counts = raw_umis$counts,
          cells = raw_umis$cells
        )
        if (!is.null(res$error)) {
          message(sprintf("%s contrast %s vs Control failed: %s", cell_group, .x, res$error$message))
          stop(res$error)
        }
        res$result
      }
    ))

  gene_map <- rowData(cg_pb_cds) %>%
    as.data.frame() %>%
    dplyr::select(gene_short_name, id) %>%
    dplyr::distinct()

  cell_perturbations <- cell_perturbations %>%
    dplyr::mutate(
      perturb_effects = purrr::map(perturb_effects, function(pe) {
        # Normalize NULL/NA to empty tibble so we don't drop everything
        if (is.null(pe) || (is.atomic(pe) && length(pe) == 1 && is.na(pe))) {
          return(tibble::tibble())
        }
        pe
      })
    ) %>%
    tidyr::unnest(perturb_effects, keep_empty = TRUE) %>%
    { if (!"id" %in% colnames(.)) {
        warning(sprintf("%s: perturb_effects lacked id column; populating from gene_map.", cell_group))
        # gene_map rows align to cg_pb_cds rows; recycle as needed but truncate to available rows
        ids_fill <- rep(gene_map$id, length.out = nrow(.))
        dplyr::mutate(., id = ids_fill)
      } else {
        .
      } } %>%
    # with a batch term: how many batches hold both groups, and each group's UMIs in them (the genes with
    # none carry no information about the contrast; annotate_empirical_fdr_model marks them untested)
    { if (is.null(batch_parts)) . else {
        u <- function(lv) if (is.null(raw_umis)) rep(0, nrow(.)) else
          as.numeric(raw_umis$counts[match(.$id, rownames(raw_umis$counts)), lv])
        sh <- batch_parts$bt %in% batch_parts$shared
        dplyr::mutate(., n_shared_batches = length(batch_parts$shared),
                      umi_pert_shared = u(batch_parts$oth), umi_ctrl_shared = u(control_ids[1]),
                      # embryos (this cell type's pseudobulks) in the batches holding both groups: the only
                      # embryos the batch-term contrast is estimated from (McClintock warns when controls are few)
                      n_pert_pb_shared = sum(batch_parts$isc & sh), n_ctrl_pb_shared = sum(!batch_parts$isc & sh))
      } } %>%
    dplyr::left_join(gene_map, by = "id") %>%
    dplyr::group_by(term) %>%
    tidyr::nest("perturb_effects" = -term)


  message(paste("\tcontrasts complete for", unique(perturbation_ids)))

  # cell_perturbations = cell_perturbations %>%
  #   tidyr::unnest(perturb_effects) %>%
  #   left_join(rowData(pb_cds) %>% as.data.frame %>% select(id, gene_short_name), by = c("id" = "id"))  %>%
  #   group_by(term) %>% tidyr::nest() %>% dplyr::rename(perturb_effects = data)



  if (exclude_results_below_ambient & is.null(ambient_estimate_matrix) == FALSE) {
    message("\tfiltering contrast for ambient RNA")
    ambient_res <- cell_perturbations %>%
      tidyr::unnest(ambient_effects) %>%
      dplyr::filter((ctrl_to_ambient_p_value < 0.05 & ctrl_to_ambient_shrunken_lfc > 0) |
        (perturb_to_ambient_p_value < 0.05 & perturb_to_ambient_shrunken_lfc > 0)) %>%
      dplyr::select(term, id)

    # perturb_res = left_join(cell_perturbations %>%
    #                         dplyr::select(-ambient_effects) %>%
    #                         tidyr::unnest(perturb_effects),
    #                         ambient_res, by=c("term", "id"))

    perturb_res <- left_join(ambient_res,
      cell_perturbations %>%
        dplyr::select(-ambient_effects) %>%
        tidyr::unnest(perturb_effects),
      by = c("term", "id")
    )

    perturb_res <- perturb_res %>%
      dplyr::left_join(rowData(pb_cds) %>% as.data.frame() %>% dplyr::select(id, gene_short_name), by = c("id" = "id"))

    # cell_perturbations = perturb_res %>%
    #  group_by(term) %>% tidyr::nest()
  }

  if (is.null(write_dir) == FALSE) {
    message(paste("\twriting output to", write_dir))
    cell_group_no_spaces <- gsub("[[:punct:]]", "", cell_group)
    cell_group_no_spaces <- gsub(" ", "_", cell_group_no_spaces)
    print(colnames(cell_perturbations))
    deg_out <- cell_perturbations %>% tidyr::unnest(perturb_effects)

    write_timer <- proc.time()
    write.csv(deg_out %>% mutate(cell_group = cell_group),
      file = paste0(write_dir, "/", cell_group, "_within_node_degs.csv"),
      row.names = FALSE
    )
    write_time <- elapsed_sec(write_timer)
    result_out <- NULL
  } else {
    write_time <- 0
    deg_out <- cell_perturbations %>% tidyr::unnest(perturb_effects)
    result_out <- cell_perturbations
  }

  if (return_perf) {
    perf_row <- tryCatch({
      if (!is.null(deg_out) && !is.data.frame(deg_out)) {
        deg_out <- as.data.frame(deg_out)
      }
      deg_yield <- tryCatch(
        compute_deg_yield(deg_out, alpha),
        error = function(e) {
          warning(sprintf("%s: compute_deg_yield failed (%s); setting NA.", cell_group, e$message))
          NULL
        }
      )
      # normalize to list with expected fields
      if (!is.list(deg_yield)) {
        deg_yield <- list()
      }
      defaults <- list(
        n_genes_written = nrow(deg_out),
        n_degs_sig = NA_real_,
        n_degs_sig_up = NA_real_,
        n_degs_sig_down = NA_real_,
        n_padj_le_0.01 = NA_real_,
        n_padj_le_0.05 = NA_real_,
        n_padj_le_0.10 = NA_real_
      )
      deg_yield <- utils::modifyList(defaults, deg_yield, keep.null = TRUE)
      n_genes_after_bg <- nrow(cg_pb_cds)
      tibble::tibble(
        scope = "cell_group",
        cell_group = cell_group,
        n_genes_total = n_genes_total,
        n_genes_tested = n_genes_after_bg,
        n_degs_sig = deg_yield$n_degs_sig,
        n_degs_sig_up = deg_yield$n_degs_sig_up,
        n_degs_sig_down = deg_yield$n_degs_sig_down,
        alpha = alpha,
        n_pseudobulks_total = ncol(detection_mat),
        n_pseudobulks_ctrl = sum(ctrl_mask),
        n_pseudobulks_perturb = sum(perturb_mask),
        n_models_total = n_models_total,
        n_models_non_fail = n_models_non_fail,
        perf_failure_reason = if (n_models_non_fail == 0) "no_nonfail_models" else NA_character_,
        runtime_model = model_time,
        runtime_pseudobulk = NA_real_,
        runtime_filter = NA_real_,
        runtime_write = write_time,
        filter_mode = filter_mode,
        filter_only = FALSE,
        timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE)
      )
    }, error = function(e) {
      warning(sprintf("%s: perf logging failed (%s); returning stub.", cell_group, e$message))
      make_missing_arm_perf(paste0("perf_logging_error:", e$message))
    })

    return(list(result = result_out, perf = perf_row))
  }

  return(result_out)
}



#' @noRd
extract_dispersion_helper <- function(model, model_summary) {
  disp_res <- if (class(model)[1] == "speedglm") {
    model_summary$dispersion
  } else if (class(model)[1] == "negbin") {
    model_summary$dispersion
  } else if (class(model) == "zeroinfl") {
    model_summary$dispersion
  } else {
    model_summary$dispersion
  }
}

#' Does the installed speedglm take a dispersion in summary()?
#'
#' The lab fork (cole-trapnell-lab/speedglm) has `summary.speedglm(object, dispersion = NULL, ...)`.
#' CRAN speedglm has `summary.speedglm(object, correlation = FALSE, ...)`: a dispersion passed to it
#' is taken as `correlation` (or lost in `...`) and ignored without a warning.
#' @noRd
.speedglm_takes_dispersion <- function() {
  f <- utils::getS3method("summary", "speedglm", optional = TRUE, envir = asNamespace("speedglm"))
  !is.null(f) && "dispersion" %in% names(formals(f))
}

#' Recompute each model's summary with a chosen dispersion
#'
#' Standard errors in the summary scale with the square root of the dispersion. For speedglm models
#' the dispersion is passed by name, and the function stops if the installed speedglm cannot take
#' it (see `.speedglm_takes_dispersion()`), because the standard errors would then silently use
#' each gene's raw dispersion instead. `dispersion_type = "estimated"` passes each model's own
#' dispersion, which is what any speedglm uses by default, so it is not checked.
#' @noRd
update_summary <- function(model_tbl, dispersion_type = c("max", "fitted", "estimated"), min_dispersion = 1) {
  dispersion_type <- match.arg(dispersion_type)
  is_speedglm <- vapply(model_tbl$model, inherits, logical(1), what = "speedglm")
  if (dispersion_type != "estimated" && any(is_speedglm) && !.speedglm_takes_dispersion()) {
    stop(
      sprintf(
        paste0(
          "The installed speedglm (%s, in %s) has no `dispersion` argument in summary.speedglm(), so the ",
          "%s dispersion would be ignored and standard errors would use each gene's raw dispersion. ",
          "Install the lab fork: remotes::install_github(\"cole-trapnell-lab/speedglm\")."
        ),
        as.character(utils::packageVersion("speedglm")), dirname(find.package("speedglm")), dispersion_type
      ),
      call. = FALSE
    )
  }
  summary_with_dispersion <- function(model, dispersion) {
    if (inherits(model, "speedglm")) summary(model, dispersion = dispersion) else summary(model, dispersion)
  }
  model_tbl <- model_tbl %>% mutate(
    disp_for_test = dplyr::case_when(
      dispersion_type == "estimated" ~ dispersion,
      dispersion_type == "fitted" ~ disp_fit,
      dispersion_type == "max" ~ pmax(disp_fit, dispersion, min_dispersion),
      .default = dispersion
    ),
    model_summary = purrr::map2(model, .y = disp_for_test, .f = summary_with_dispersion)
  )
  return(model_tbl)
}


#' Calculate GSEA Enrichment on State-Specific Genes
#'
#' This function calculates Gene Set Enrichment Analysis (GSEA) enrichment scores
#' for state-specific genes based on their pattern activity scores.
#'
#' @param gene_patterns_within_state_graph A data frame containing gene pattern activity scores.
#' @param gene_df A data frame containing gene information with columns `gene_short_name` and `gs_name`.
#' @param sig_thresh A numeric value specifying the significance threshold for adjusted p-values. Default is 0.1.
#' @param seed_key An optional character string identifying this call, used to derive a
#'   deterministic RNG seed (fgseaMultilevel is Monte Carlo). Defaults to NULL, in which case
#'   the seed is derived from `gene_ranking`/`gene_set_list` themselves, so results are still
#'   reproducible per-input without requiring the caller to supply anything.
#'
#' @return A tibble containing the GSEA results filtered by the specified significance threshold.
#'
#' @examples
#' \dontrun{
#' gene_patterns_within_state_graph <- data.frame(
#'   pattern_activity_score = matrix(runif(100), ncol = 1),
#'   gene_short_name = sample(letters, 100, replace = TRUE)
#' )
#' gene_df <- data.frame(
#'   gene_short_name = sample(letters, 100, replace = TRUE),
#'   gs_name = sample(LETTERS[1:5], 100, replace = TRUE)
#' )
#' result <- calc_gsea_enrichment_on_state_specific_genes(gene_patterns_within_state_graph, gene_df)
#' }
#' @export
calc_gsea_enrichment_on_state_specific_genes <- function(gene_patterns_within_state_graph,
                                                         gene_df,
                                                         sig_thresh = 0.1,
                                                         seed_key = NULL) {
  gene_set_list <- split(x = gene_df$gene_short_name, f = gene_df$gs_name)
  gene_ranking <- gene_patterns_within_state_graph$pattern_activity_score[, 1]
  names(gene_ranking) <- gene_patterns_within_state_graph %>% pull(gene_short_name)
  if (is.null(seed_key)) {
    seed_key <- paste(c(names(gene_ranking), names(gene_set_list)), collapse = "|")
  }
  seed <- .fgsea_seed_from_key(seed_key)
  gsea_res <- withr::with_seed(seed, {
    fgsea::fgsea(pathways = gene_set_list, stats = gene_ranking)
  }) %>% as_tibble()
  gsea_res <- gsea_res %>% filter(padj < sig_thresh)
  return(gsea_res)
}

#' Calculate Pathway Enrichment on State-Specific Genes
#'
#' This function calculates pathway enrichment for a given set of state-specific genes.
#'
#' @param gene_df A data frame containing gene information, with at least one column named `gene_short_name` that contains gene symbols.
#' @param msigdbr_t2g A data frame containing the TERM2GENE mapping from the MSigDB database.
#' @param sig_thresh A numeric value specifying the significance threshold for enrichment results. Default is 0.1.
#' @param ... Additional arguments passed to the `clusterProfiler::enricher` function.
#'
#' @return A tibble containing the enrichment results.
#' @importFrom dplyr %>%
#' @export
calc_pathway_enrichment_on_state_specific_genes <- function(gene_df, msigdbr_t2g, sig_thresh = 0.1, ...) {
  gene_symbols_vector <- gene_df$gene_short_name
  enrich_res <- clusterProfiler::enricher(gene = gene_symbols_vector, TERM2GENE = msigdbr_t2g, ...) %>% as_tibble()
  return(enrich_res)
}


#' Function to find differentially expressed genes (DEGs) within a cell type
#'
#' This function identifies DEGs within a specified cell type by fitting models to pseudobulked cell data.
#'
#' @param ccm A list containing the output from `fit_genotype_ccm`.
#' @param cores An integer specifying the number of cores to use for parallel processing. Default is 1.
#' @param cell_agg_fun A character string specifying the function to use for cell aggregation. Options are "sum" or "mean". Default is "sum".
#' @param ... Additional filtering criteria for subsetting cell types.
#'
#' @return A list of fitted models for each gene.
#'
#' @examples
#' # Example usage:
#' # ccm <- fit_genotype_ccm(...)
#' # degs <- fit_genotype_deg(ccm, cores = 2, cell_agg_fun = "mean", cell_type = "T cells")
#'
#' @export
fit_genotype_deg <- function(ccm,
                             cores = 1,
                             cell_agg_fun = c("sum", "mean"),
                             ...) {
  cell_agg_fun <- match.arg(cell_agg_fun)

  # filter by cell types
  sub_ccs <- hooke:::subset_ccs(ccm@ccs, ...)
  sub_pb_cds <- hooke::pseudobulk_ccs_for_states(sub_ccs, cell_agg_fun = cell_agg_fun)
  sub_pb_cds <- add_covariate(
    sub_ccs,
    sub_pb_cds,
    ccm@info$perturbation_col
  )
  # filter by perturbation
  sub_pb_cds <- sub_pb_cds[, colData(sub_pb_cds)[[ccm@info$perturbation_col]] %in% c(ccm@info$genotype, ccm@info$ctrl_ids)]
  colData(sub_pb_cds)$knockout <- ifelse(colData(sub_pb_cds)[[ccm@info$perturbation_col]] %in% ccm@info$ctrl_ids, F, T)

  gene_fits <- fit_models(sub_pb_cds,
    model_formula_str = "~ knockout",
    weights = colData(sub_pb_cds)$num_cells_in_group,
    cores = cores
  )

  return(gene_fits)
}



#' Combine log-scale estimates of several states into their total
#'
#' For each row, the total of the states' levels on the natural scale, returned on the log scale:
#' log(sum_i exp(e_i)), computed stably. The standard error is by the delta method:
#' se^2 = sum_i w_i^2 se_i^2 with w_i = exp(e_i) / sum_j exp(e_j). A single state is returned unchanged.
#' A state with an infinite standard error makes the total's standard error infinite when it carries
#' weight: its level is unknown, so the total is too. A state with an infinite standard error and a
#' weight below `negligible_weight` adds nothing instead. That is a state with no counts for the gene
#' (the closed-form fit puts it about e^-20 below the expression threshold, with an infinite standard
#' error): it is known to be near zero, and whatever its exact level it cannot move the total.
#' Where the total is not finite (every state at -Inf, or a state at +Inf), the weight is shared equally
#' among the states at the row maximum, so the standard error is still defined.
#'
#' Standard errors are matched to estimates by row name when both matrices have row names, and by
#' position otherwise.
#'
#' @param est matrix of log-scale estimates (rows = genes, columns = states)
#' @param se matrix of their standard errors, same shape
#' @param negligible_weight a state whose share of the total is below this, and whose standard error
#'   is infinite, adds nothing to the total's standard error (default 1e-6, one part per million)
#' @return list(effect, se), named numeric vectors
#' @noRd
combine_log_states <- function(est, se, negligible_weight = 1e-6) {
  est <- as.matrix(est)
  se <- as.matrix(se)
  if (!identical(dim(est), dim(se))) {
    stop("combine_log_states: est and se must have the same dimensions.")
  }
  if (!is.null(rownames(est)) && !is.null(rownames(se)) && !identical(rownames(est), rownames(se))) {
    if (anyDuplicated(rownames(est)) > 0 || !setequal(rownames(est), rownames(se))) {
      stop("combine_log_states: est and se must have the same row names.")
    }
    se <- se[rownames(est), , drop = FALSE]
  }
  if (ncol(est) == 1) {
    return(list(effect = stats::setNames(est[, 1], rownames(est)), se = stats::setNames(se[, 1], rownames(est))))
  }
  effect <- matrixStats::rowLogSumExps(est, useNames = FALSE)
  w <- exp(est - effect)
  no_total <- which(is.infinite(effect))
  if (length(no_total) > 0) {
    at_max <- est[no_total, , drop = FALSE] == matrixStats::rowMaxs(est[no_total, , drop = FALSE], useNames = FALSE)
    w[no_total, ] <- at_max / rowSums(at_max)
  }
  v <- w^2 * se^2
  # zero weight, or an infinite standard error on a negligible share of the total: no contribution
  v[which(w == 0 | (is.infinite(se) & w < negligible_weight))] <- 0
  out_se <- sqrt(rowSums(v))
  list(effect = stats::setNames(effect, rownames(est)), se = stats::setNames(out_se, rownames(est)))
}

#' Is a contrast between two sets of states measurable for each gene?
#'
#' The knockout-contrast count gates (see `annotate_empirical_fdr_model`) applied to a contrast
#' between two sides of a state graph, each side one state or several (summed, as
#' `combine_log_states` totals them). Uses the same constants:
#'   too_few_embryos  a side has fewer than `.EFDR_MIN_PB` pseudobulks;
#'   not_replicated   fewer than `min_replicate_embryos` embryos detect the gene on either side;
#'   too_few_cells    expected detections in the thinner side, min(size) x max(detection rate),
#'                    are below `.EFDR_MIN_EXPECTED`: an absence there cannot be told from not sampling.
#'
#' @param support list with `detections` (genes x states: cells detecting the gene; for chromatin,
#'   insertions), `embryos` (genes x states: embryos detecting it), `size` (named per-state cells,
#'   or for chromatin depth in average-depth cells) and `pseudobulks` (named per-state embryo count).
#' @param side_1,side_2 state names on each side.
#' @param genes gene ids (rows of the support matrices).
#' @param min_replicate_embryos as in `annotate_empirical_fdr_model`.
#' @return logical vector over `genes`, TRUE = measurable.
#' @keywords internal
state_contrast_measurable <- function(support, side_1, side_2, genes, min_replicate_embryos = .EFDR_MIN_REP_EMB) {
  side_sum <- function(m, s) Matrix::rowSums(m[genes, s, drop = FALSE])
  size_1 <- sum(support$size[side_1]); size_2 <- sum(support$size[side_2])
  rate <- pmax(side_sum(support$detections, side_1) / size_1, side_sum(support$detections, side_2) / size_2)
  expected <- min(size_1, size_2) * rate
  emb <- pmax(side_sum(support$embryos, side_1), side_sum(support$embryos, side_2))
  enough_pb <- min(sum(support$pseudobulks[side_1]), sum(support$pseudobulks[side_2])) >= .EFDR_MIN_PB
  out <- enough_pb & is.finite(expected) & expected >= .EFDR_MIN_EXPECTED & emb >= min_replicate_embryos
  stats::setNames(out, genes)
}


#' Count-gate inputs for state-graph contrasts, from a cell count set
#'
#' Builds the `state_support` list `compare_genes_in_cell_state()` and `classify_gene_patterns()` take,
#' with the knockout gates' own quantities: cells detecting each gene per state (cells with a nonzero
#' count, aggregated with `monocle3::aggregate_gene_expression(norm_method = "binary")`), embryos
#' detecting it (pseudobulks with a nonzero value), cells per state and pseudobulks per state. Only the
#' pseudobulks the fit used count: those in `pb_cds` with at least `min_cells_per_pseudobulk` cells
#' (as `compute_glm()`), and only their cells.
#'
#' @param ccs the cell count set `pb_cds` was built from (`hooke:::pseudobulk_ccs_for_states(ccs)`).
#' @param pb_cds its pseudobulk cell_data_set.
#' @param genes gene ids to return (default: all rows of `pb_cds`).
#' @param state_term pseudobulk column holding the state.
#' @param min_cells_per_pseudobulk pseudobulks below this many cells are left out, as in the fit.
#' @return list(detections, embryos, size, pseudobulks)
#' @keywords internal
state_support_from_ccs <- function(ccs, pb_cds, genes = rownames(pb_cds), state_term = "cell_group",
                                   min_cells_per_pseudobulk = 10) {
  cd <- as.data.frame(SummarizedExperiment::colData(pb_cds))
  used <- cd$num_cells_in_group >= min_cells_per_pseudobulk
  pb_ids <- rownames(cd)[used]
  pb_state <- as.character(cd[[state_term]][used])
  states <- sort(unique(pb_state))
  ind <- Matrix::sparseMatrix(i = seq_along(pb_ids), j = match(pb_state, states), x = 1,
                              dims = c(length(pb_ids), length(states)), dimnames = list(pb_ids, states))
  embryos <- as.matrix((SingleCellExperiment::counts(pb_cds)[genes, pb_ids, drop = FALSE] > 0) %*% ind)
  size <- stats::setNames(as.vector(Matrix::colSums(ind * cd$num_cells_in_group[used])), states)
  pseudobulks <- stats::setNames(as.vector(Matrix::colSums(ind)), states)
  # cells of the used pseudobulks only, grouped by state (hooke's pseudobulk id = "<group_id>_cell_group")
  cga <- ccs@metadata[["cell_group_assignments"]]
  cell_pb <- paste(cga$group_id, "cell_group", sep = "_")
  keep <- cell_pb %in% pb_ids & rownames(cga) %in% colnames(ccs@cds)
  cell_df <- data.frame(cell = rownames(cga)[keep], state = pb_state[match(cell_pb[keep], pb_ids)])
  det <- monocle3::aggregate_gene_expression(ccs@cds[genes, cell_df$cell], cell_group_df = cell_df,
                                             norm_method = "binary", scale_agg_values = FALSE, cell_agg_fun = "sum")
  detections <- matrix(0, length(genes), length(states), dimnames = list(genes, states))
  detections[rownames(det), colnames(det)] <- as.matrix(det)
  list(detections = detections, embryos = embryos, size = size, pseudobulks = pseudobulks)
}


#' Score genes with no counts in exactly one of two states from the count likelihood
#'
#' For a gene with `K` UMIs in one state and none in the other, the data say one thing: the empty state's
#' rate is below about one UMI in the cells it had. An effect with a standard error cannot carry that: the
#' half-count standard error gives such a gene a z near 2 whether 3 UMIs were expected in the empty state
#' or 300. This function scores the gene from the likelihood itself.
#'
#' Let `E` be the UMIs expected in the empty state at no (centred) effect: the other state's UMIs times
#' the ratio of the two states' exposures. That ratio is read off the fit, as the median over genes with
#' at least `offset_min_umis` UMIs in both states of log(UMIs 1 / UMIs 2) minus the centred effect (when
#' at least `offset_min_genes` genes qualify), else taken as the ratio of the states' cells shifted by the
#' centring. Given the `K` UMIs seen, the probability that all of them fall in the other state when the
#' true effect is `x` is `(1 + (E / K) exp(s x))^-(K / disp)`, with `s = +1` when state 1 is the empty one
#' (`x` is state 1 minus state 2) and `-1` when state 2 is: the Poisson likelihood conditioned on the
#' total, raised to `1 / disp` (quasi-Poisson). `disp` is the fit's dispersion on the UMI scale, the
#' non-empty state's squared standard error times its UMIs, never taken below `disp_floor`: under a
#' dispersion below 1 a gene would claim more evidence than counting alone allows (at equal rates the
#' chance that all `K` UMIs land in one state is exactly `(1 + E / K)^-K`).
#'
#' The lfsr is the posterior probability, under ashr's fitted prior `g` (a point mass at zero plus
#' uniforms), that the effect is zero or has the other sign, computed as ashr computes it but with this
#' likelihood in place of the normal one (`.unimix_lfsr()`). The z returned is the likelihood-ratio z for
#' no effect, `sqrt(2 (K / disp) log(1 + E / K))`, negative when state 1 is the empty one: the statistic
#' the empirical null prices these genes on.
#'
#' @param effect Centred effect per gene (state 1 minus state 2).
#' @param centre The value subtracted from the raw effects (0 when they were not centred).
#' @param umis_1,umis_2 UMIs per gene in each state (raw counts, summed over the state's cells).
#' @param cells_1,cells_2 Cells in each state.
#' @param se_1,se_2 Standard error of each state's estimate (infinite for a state with no counts).
#' @param g ashr's fitted prior (`fitted_g`, class `unimix`). With any other prior, or `NULL` (a failed
#'   fit), no lfsr is computed.
#' @param disp_floor Smallest dispersion used.
#' @param offset_min_umis,offset_min_genes See above.
#' @return A list of per-gene vectors: `scored` (logical: the lfsr below replaces ashr's), `lfsr`, `z` and
#'   `expected_umis` (`z` and `expected_umis` are given for every gene with one empty state and a finite
#'   z; `lfsr` only where scored).
#' @keywords internal
zero_count_scores <- function(effect, centre = 0, umis_1, umis_2, cells_1, cells_2, se_1, se_2, g,
                              disp_floor = 1, offset_min_umis = 20, offset_min_genes = 30L) {
  n <- length(effect)
  umis_1 <- as.numeric(umis_1); umis_2 <- as.numeric(umis_2)
  out <- list(scored = rep(FALSE, n), lfsr = rep(NA_real_, n), z = rep(NA_real_, n), expected_umis = rep(NA_real_, n))
  one_empty <- is.finite(umis_1) & is.finite(umis_2) & xor(umis_1 == 0, umis_2 == 0)
  if (!any(one_empty)) return(out)
  both <- is.finite(umis_1) & is.finite(umis_2) & umis_1 >= offset_min_umis & umis_2 >= offset_min_umis & is.finite(effect)
  offset <- if (sum(both) >= offset_min_genes) stats::median(log(umis_1[both] / umis_2[both]) - effect[both])
            else log(cells_1 / cells_2) + centre
  k_other <- pmax(umis_1, umis_2)
  expected <- ifelse(umis_1 == 0, umis_2 * exp(offset), umis_1 * exp(-offset))
  se_other <- ifelse(umis_1 == 0, se_2, se_1)
  phi <- pmax(se_other^2 * k_other, disp_floor)
  z <- sqrt(2 * k_other * log1p(expected / k_other) / phi)
  ok <- one_empty & is.finite(z) & z > 0 & is.finite(effect)
  if (!any(ok)) return(out)
  w <- which(ok)
  empty_1 <- umis_1[w] == 0
  out$expected_umis[w] <- expected[w]
  out$z[w] <- ifelse(empty_1, -z[w], z[w])
  if (is.null(g) || !inherits(g, "unimix")) return(out)
  out$lfsr[w] <- .unimix_lfsr(g, nq = k_other[w] / phi[w], r = expected[w] / k_other[w], sgn = ifelse(empty_1, 1, -1))
  out$scored[w] <- TRUE
  out
}

# lfsr under ashr's fitted prior (unimix: a point mass at zero plus uniforms on [a_k, b_k]) for the
# zero-count likelihood L(x) = (1 + r exp(sgn x))^-nq, one gene per element of nq / r / sgn. The posterior
# is integrated on a grid holding every breakpoint of the prior and zero (trapezoids, spacing at most
# `hmax`, at least `m` pieces between breakpoints). The lfsr is ashr's (compute_lfsr): the smaller of the
# two sign probabilities plus the probability of zero. With a normal likelihood in place of L this
# reproduces ashr's own lfsr to about 5e-5.
.unimix_lfsr <- function(g, nq, r, sgn, m = 30L, hmax = 0.04, chunk = 1500L) {
  .unimix_posterior(g, function(x, ix) -nq[ix] * log1p(r[ix] * exp(outer(sgn[ix], x))), length(nq),
                    m = m, hmax = hmax, chunk = chunk)$lfsr
}

# Posterior mean, sd and lfsr under a unimix prior for any log-likelihood llfun(x, ix): a matrix, one row per
# gene in ix, one column per value of x.
.unimix_posterior <- function(g, llfun, n, m = 30L, hmax = 0.04, chunk = 1500L) {
  point <- (g$b - g$a) < 1e-12; keep <- g$pi > 1e-12
  pi0 <- sum(g$pi[point & keep])
  ua <- g$a[!point & keep]; ub <- g$b[!point & keep]; up <- g$pi[!point & keep]
  if (!length(up)) return(list(pm = rep(0, n), psd = rep(0, n), lfsr = rep(1, n)))   # all mass at zero
  br <- sort(unique(c(ua, ub, 0)))
  x <- c(unlist(lapply(seq_len(length(br) - 1L), function(i) {
    k <- max(m, ceiling((br[i + 1L] - br[i]) / hmax))
    seq(br[i], br[i + 1L], length.out = k + 1L)[-(k + 1L)]
  })), br[length(br)])
  G <- length(x); dx <- diff(x)
  ia <- match(ua, x); ib <- match(ub, x); i0 <- match(0, x); wt <- up / (ub - ua)
  stopifnot(!anyNA(c(ia, ib, i0)))
  res <- list(pm = numeric(n), psd = numeric(n), lfsr = numeric(n))
  for (ix in split(seq_len(n), ceiling(seq_len(n) / chunk))) {
    nn <- length(ix)
    ll <- llfun(x, ix); ll0 <- llfun(0, ix)[, 1]
    mx <- pmax(do.call(pmax, as.data.frame(ll)), ll0)
    L <- exp(ll - mx); L0 <- exp(ll0 - mx)
    cum <- function(M) {                                   # integral from x[1] to each grid point (trapezoids)
      tr <- (M[, -1L, drop = FALSE] + M[, -G, drop = FALSE]) * rep(dx / 2, each = nn)
      for (j in seq_len(G - 1L)[-1L]) tr[, j] <- tr[, j] + tr[, j - 1L]
      cbind(0, tr)
    }
    xr <- rep(x, each = nn)
    C0 <- cum(L); C1 <- cum(L * xr); C2 <- cum(L * xr^2)
    between <- function(C, hi, lo) drop((C[, hi, drop = FALSE] - C[, lo, drop = FALSE]) %*% wt)
    total <- pi0 * L0 + between(C0, ib, ia)
    negative <- between(C0, pmin(ib, i0), pmin(ia, i0)) / total
    zero <- pi0 * L0 / total
    pm <- between(C1, ib, ia) / total
    res$pm[ix] <- pm
    res$psd[ix] <- sqrt(pmax(between(C2, ib, ia) / total - pm^2, 0))
    res$lfsr[ix] <- ifelse(negative > 0.5 * (1 - zero), 1 - negative, negative + zero)
  }
  res
}

# UMIs (raw counts) per gene and perturbation in one cell group, summed over the cells behind its
# pseudobulks, and the cells in each perturbation. The pseudobulks hold size-factor-normalised values;
# the zero-count likelihood in contrast_helper needs the counts themselves. NULL if no cell maps.
.raw_umis_by_perturbation <- function(ccs, cg_pb_cds) {
  cga <- ccs@metadata[["cell_group_assignments"]]
  pb_ids <- colnames(cg_pb_cds)
  cell_pb <- paste(cga$group_id, "cell_group", sep = "_")
  keep <- cell_pb %in% pb_ids & rownames(cga) %in% colnames(ccs@cds)
  if (!any(keep)) return(NULL)
  pert <- colData(cg_pb_cds)$perturbation
  lev <- if (is.factor(pert)) levels(pert) else sort(unique(as.character(pert)))
  cell_pert <- as.character(pert)[match(cell_pb[keep], pb_ids)]
  # dgCMatrix, not the generic CsparseMatrix: a BPCells-backed matrix converts only to the former
  X <- methods::as(SingleCellExperiment::counts(ccs@cds)[rownames(cg_pb_cds), rownames(cga)[keep], drop = FALSE],
                   "dgCMatrix")
  A <- Matrix::sparseMatrix(i = seq_along(cell_pert), j = match(cell_pert, lev), x = 1,
                            dims = c(length(cell_pert), length(lev)), dimnames = list(NULL, lev))
  K <- as.matrix(X %*% A)
  dimnames(K) <- list(rownames(cg_pb_cds), lev)
  list(counts = K, cells = stats::setNames(as.numeric(table(factor(cell_pert, levels = lev))), lev))
}


#' The reverse of a contrast_helper result
#'
#' contrast_helper(b, a) is the mirror of contrast_helper(a, b): the thresholded effects and the
#' standard errors are symmetric in the two sides and ashr's uniform prior is fitted with mode 0, so
#' the reverse has negated raw and shrunken log fold changes and the same standard errors, p values
#' and log mean expression (checked to 1e-7, the ashr optimizer's tolerance). Computing one direction
#' and mirroring it halves the ashr fits in compare_genes_in_cell_state.
#'
#' @param res a contrast_helper result with column prefix `from`
#' @param from,to the prefix of `res` and the prefix of the mirrored result
#' @keywords internal
mirror_contrast <- function(res, from, to) {
  for (col in c("raw_lfc", "shrunken_lfc")) res[[paste(from, col, sep = "_")]] <- -res[[paste(from, col, sep = "_")]]
  if ("effect_skew" %in% names(res)) res$effect_skew <- -res$effect_skew
  if ("coefficient_mode" %in% names(res)) res$coefficient_mode <- -res$coefficient_mode
  names(res) <- sub(paste0("^", from, "_"), paste0(to, "_"), names(res))
  res
}


# state 1 - state 2
# is state 1 higher
#
#' Contrast Helper Function
#'
#' This function calculates the contrast between two states using provided effect matrices and standard error matrices.
#'
#' @param state_1 A vector of column indices or names for the first state in the PEM and PSEM matrices.
#' @param state_2 A vector of column indices or names for the second state in the PEM and PSEM matrices.
#' @param PEM A matrix of posterior effect means.
#' @param PSEM A matrix of posterior standard errors of the means.
#' @param PEM_2 An optional second matrix of posterior effect means. Defaults to PEM.
#' @param PSEM_2 An optional second matrix of posterior standard errors of the means. Defaults to PSEM.
#' @param prefix An optional prefix to add to the column names of the resulting data frame.
#' @param ash.control A list of control parameters for the `ashr::ash` function, including `mixcompdist` and `mode`.
#' @param cv_threshold A numeric value specifying the coefficient of variation threshold. Defaults to 10.
#' @param disp Optional per-gene fitted dispersion, named by gene id (the fit's `disp_fit`). When given, a
#'   gene over `cv_threshold` is scored with the half-count standard error: a state with no counts (infinite
#'   standard error) is scored as if it held half a count, `sqrt(disp / 0.5)`, and the two sides' standard
#'   errors add in quadrature as for every other gene. When `NULL`, such a gene takes the smaller of the two
#'   standard errors (the previous rule, still used by the cell-state-graph contrasts).
#' @param counts,cells Optional UMIs (raw counts; genes x states matrix, rownames gene ids) and cells
#'   (named numeric) per state. When both are given with `disp`, and each side is a single state, the
#'   result gains the columns `zero_count_z` and `zero_count_expected_umis`, and a gene with no counts in
#'   exactly one state has its `p_value` (the lfsr) replaced by the one from the count likelihood under the
#'   prior ashr fitted here (see `zero_count_scores()`). Its effect, standard error and shrunken effect are
#'   unchanged. The centring (when `ash.control$mode` gives an interval) then uses only the genes with UMIs
#'   in both states.
#'
#' @return A tibble containing the contrast results, including raw and shrunken log fold changes, standard errors, p-values, and other metrics.
#'
#' @details
#' When `state_1` or `state_2` names several states (for example the parents of a cell state), they are
#' combined into their total on the natural scale, log(sum(exp(estimate))), with a delta-method standard
#' error. They are not summed on the log scale, which would multiply their levels. A gene at the same
#' level in a state and in each of its k parents therefore has a raw contrast of -log(k). When
#' `ash.control$mode` gives an interval, the median contrast is subtracted, which removes that offset, so
#' the state is compared with the average of the combined states. A gene can then be called higher than
#' its parents without being higher than each one of them.
#'
#' @importFrom Matrix rowSums
#' @importFrom ashr ash
#' @importFrom tibble tibble
#' @importFrom stats pnorm
#'
#' @examples
#' # Example usage:
#' contrast_res <- contrast_helper(
#'   state_1 = c("state1_col1", "state1_col2"),
#'   state_2 = c("state2_col1", "state2_col2"),
#'   PEM = pem_matrix,
#'   PSEM = psem_matrix
#' )
contrast_helper <- function(state_1,
                            state_2,
                            PEM,
                            PSEM,
                            PEM_2 = PEM,
                            PSEM_2 = PSEM,
                            prefix = NULL,
                            n = NULL, 
                            ash.control = NULL,
                            cv_threshold = NULL, 
                            abs_expr_thresh = 1e-3,
                            disp = NULL,
                            counts = NULL,
                            cells = NULL) {
  # Validate column presence
  state_1 <- intersect(state_1, colnames(PEM))
  state_2 <- intersect(state_2, colnames(PEM_2))
  if (length(state_1) == 0 || length(state_2) == 0) {
    stop("contrast_helper: missing columns for state_1/state_2 in PEM; check factor levels.")
  }
  
  ash.mixcompdist <- "uniform"
  coefficient_mode <- 0

  if (is.null(ash.control) == FALSE) {
    if (is.null(ash.control[["mixcompdist"]]) == FALSE) {
      ash.mixcompdist <- ash.control[["mixcompdist"]]
    }
    if (is.null(ash.control[["mode"]]) == FALSE) {
      coefficient_mode <- ash.control[["mode"]]
    }
  }

  ids <- intersect(rownames(PEM), rownames(PEM_2))
  if (length(ids) == 0 || all(is.na(ids))) {
    ids <- rownames(PEM)
  }
  if (length(ids) == 0 || all(is.na(ids))) {
    ids <- as.character(seq_len(nrow(PEM)))
    rownames(PEM) <- ids
    rownames(PSEM) <- ids
    rownames(PEM_2) <- ids
    rownames(PSEM_2) <- ids
  }

  # Several states (e.g. a cell state's parents) are combined into their total: log(sum(exp(estimate))).
  # The estimates are log scale, so summing them directly would multiply the states' levels.
  state_1_combined <- combine_log_states(PEM[, state_1, drop = F], PSEM[, state_1, drop = F])
  state_1_effects <- state_1_combined$effect
  state_1_effects_se <- state_1_combined$se

  state_2_combined <- combine_log_states(PEM_2[, state_2, drop = F], PSEM_2[, state_2, drop = F])
  state_2_effects <- state_2_combined$effect
  state_2_effects_se <- state_2_combined$se

  log_mean_expression <- log(exp(state_1_effects[ids]) + exp(state_2_effects[ids]))

  effect_est <- state_1_effects[ids] - state_2_effects[ids]
  
  # if the CV is big, take the smaller standard error
  if (is.null(cv_threshold) == FALSE) {
    
    cv_state_1 <- state_1_effects_se[ids] * sqrt(n) / state_1_effects[ids]
    cv_state_2 <- state_2_effects_se[ids] * sqrt(n) / state_2_effects[ids]
    
    # get the max of each id
    cv_max <- pmax(abs(cv_state_1), abs(cv_state_2))
    
    reliable_state_1_effects = abs(cv_state_1) < cv_threshold
    reliable_state_2_effects = abs(cv_state_2) < cv_threshold
    
    # what is the smallest nonzero expression value in each condition; a side with no reliable
    # effect at all (e.g. a very thin state) has nothing to threshold to, so it is left as is
    # (min() over an empty set would be Inf and turn every effect into NaN)
    min_reliable <- function(effects, reliable) {
      r <- which(reliable)
      if (length(r)) min(effects[r]) else -Inf
    }
    min_state_1_effect = min_reliable(state_1_effects, reliable_state_1_effects)
    min_state_2_effect = min_reliable(state_2_effects, reliable_state_2_effects)
    
    # set any gene that has a lower value to that determined threshold value
    state_1_effects_thresholded = pmax(state_1_effects, min_state_1_effect)
    state_2_effects_thresholded = pmax(state_2_effects, min_state_2_effect)
    
    effect_est = state_1_effects_thresholded[ids] - state_2_effects_thresholded[ids]
    
    if (is.null(disp)) {
      # previous rule: things that have been cv thresholded have been capped, take the smaller std error
      high_cv_se <- pmin(state_1_effects_se[ids], state_2_effects_se[ids])
    } else {
      # half-count standard error: a side with no counts (infinite standard error) is scored as half a count,
      # sqrt(disp / 0.5), and the two sides add in quadrature. The smaller-SE rule scored an empty side as if
      # it carried no uncertainty at all, so a gene absent from a few embryos looked as certain as the other side.
      # A gene with no fitted dispersion keeps the previous rule.
      half <- 2 * as.numeric(disp[ids])
      v1 <- ifelse(is.finite(state_1_effects_se[ids]), state_1_effects_se[ids]^2, half)
      v2 <- ifelse(is.finite(state_2_effects_se[ids]), state_2_effects_se[ids]^2, half)
      high_cv_se <- ifelse(is.finite(v1) & is.finite(v2), sqrt(v1 + v2),
                           pmin(state_1_effects_se[ids], state_2_effects_se[ids]))
    }
    se_est <- ifelse(cv_max > cv_threshold,
                     high_cv_se,
                     sqrt(state_1_effects_se[ids]^2 + state_2_effects_se[ids]^2))
    
    
  } else {
    se_est <- sqrt(state_1_effects_se[ids]^2 + state_2_effects_se[ids]^2)
  }

  up_down_large_effect_skew <- NA
  effect_skewness_classic <- NA
  centre_applied <- 0
  if (length(coefficient_mode) >= 2) {
    extreme_effect_upper_thresh <- max(coefficient_mode[1:2])
    extreme_effect_lower_thresh <- min(coefficient_mode[1:2])

    num_large_up_effects <- sum(effect_est > extreme_effect_upper_thresh)
    num_large_down_effects <- sum(effect_est < extreme_effect_lower_thresh)
    # A zero count on either side has no finite log ratio; report NA rather
    # than +/-Inf (or NaN when both are zero).
    up_down_large_effect_skew <- if (isTRUE(num_large_up_effects > 0 && num_large_down_effects > 0)) {
      log(num_large_up_effects / num_large_down_effects)
    } else {
      NA_real_
    }
    # if (abs(up_down_large_effect_skew) > log(2)){
    #  ash.mixcompdist = "halfuniform"
    # }

    numerical_mode <- function(x) {
      median(x)
    }

    in_window <- effect_est > extreme_effect_lower_thresh & effect_est < extreme_effect_upper_thresh
    effect_mode_range <- effect_est[in_window]
    coefficient_mode <- numerical_mode(effect_mode_range)
    # Centre on the genes with UMIs in BOTH groups when the per-state UMIs are given (one state a side):
    # a gene with no UMIs in one group sits at that group's floor value, and enough of them set the median
    # of all genes and shift every effect in the cell type. If no gene qualifies, the median of all genes
    # in the window is kept.
    if (!is.null(counts) && length(state_1) == 1 && length(state_2) == 1 &&
        all(c(state_1, state_2) %in% colnames(counts))) {
      rk <- match(ids, rownames(counts))
      both <- !is.na(rk) & counts[rk, state_1] > 0 & counts[rk, state_2] > 0
      both[is.na(both)] <- FALSE
      if (any(both & in_window)) {
        coefficient_mode <- numerical_mode(effect_est[both & in_window])
      } else {
        message("contrast_helper: no gene has UMIs in both groups; centring on all genes in the window")
      }
    }

    effect_est <- effect_est - coefficient_mode
    centre_applied <- coefficient_mode
  }

  shrunken_res <- tryCatch(
    {
      ashr::ash(effect_est, se_est, method = "fdr", mixcompdist = ash.mixcompdist, mode = 0)
    },
    error = function(e) {
      print(e)
      res <- list(
        result = list(
          PosteriorMean = rep(0, length(ids)),
          PosteriorSD = rep(Inf, length(ids)),
          lfsr = rep(1, length(ids))
        )
      )
      return(res)
    }
  )

  # A gene with no counts in exactly one of the two states. The half-count standard error gives every such
  # gene about the same z (near 2) however many counts were expected where none were seen, so ashr cannot
  # tell 3 expected from 300. Its lfsr is recomputed from the count likelihood under the prior ashr has just
  # fitted to this contrast (zero_count_scores). Everything else about the row stays as ashr left it,
  # including the shrunken effect and its standard error.
  lfsr <- shrunken_res$result$lfsr
  zero_count <- NULL
  if (!is.null(disp) && !is.null(counts) && !is.null(cells) && length(state_1) == 1 && length(state_2) == 1 &&
      all(c(state_1, state_2) %in% colnames(counts)) && all(c(state_1, state_2) %in% names(cells))) {
    rk <- match(ids, rownames(counts))
    zero_count <- zero_count_scores(
      effect = effect_est, centre = centre_applied,
      umis_1 = counts[rk, state_1], umis_2 = counts[rk, state_2],
      cells_1 = cells[[state_1]], cells_2 = cells[[state_2]],
      se_1 = state_1_effects_se[ids], se_2 = state_2_effects_se[ids],
      g = shrunken_res$fitted_g
    )
    lfsr[zero_count$scored] <- zero_count$lfsr[zero_count$scored]
  }

 contrast_res <- tidyr::tibble(
    id = ids, # row.names(PEM),
    raw_lfc = effect_est,
    raw_lfc_se = se_est,
    raw_p_value = pnorm(abs(effect_est), sd = se_est, lower.tail = FALSE),
    shrunken_lfc = shrunken_res$result$PosteriorMean,
    shrunken_lfc_se = shrunken_res$result$PosteriorSD,
    p_value = lfsr,
    # ash_mixcompdist=ash.mixcompdist,
    effect_skew = up_down_large_effect_skew,
    log_mean_expression,
    coefficient_mode
  )
  if (!is.null(zero_count)) {
    contrast_res$zero_count_z <- zero_count$z
    contrast_res$zero_count_expected_umis <- zero_count$expected_umis
  }

  if (!is.null(prefix)) {
    colnames(contrast_res)[2:7] <- paste(prefix, colnames(contrast_res)[2:7], sep = "_")
  }
  return(contrast_res)
}


#' Compare Genes in Cell State
#'
#' This function compares gene expression levels in a given cell state with its parent, sibling, and child states.
#'
#' @param cell_state A character string representing the cell state to be analyzed.
#' @param state_graph An igraph object representing the state graph.
#' @param estimate_matrix A matrix of estimated gene expression values.
#' @param stderr_matrix A matrix of standard errors for the estimated gene expression values.
#' @param state_term A character string representing the state term. Default is "cell_group".
#' @param log_fc_thresh A numeric value representing the log fold change threshold. Default is 1.
#' @param abs_expr_thresh A numeric value representing the absolute expression threshold. Default is 1e-3.
#' @param sig_thresh A numeric value representing the significance threshold. Default is 0.05.
#' @param cores An integer representing the number of cores to use for parallel processing. Default is 1.
#' @param expected_effect_mode_interval A numeric vector representing the expected effect mode interval. Default is c(-10, 10).
#' @param cv_threshold A numeric value representing the coefficient of variation threshold. Default is 10.
#' @param state_support Optional list of per-state counts for the knockout count gates (see
#'   `state_contrast_measurable()`): `detections` and `embryos` (genes x states), `size` and `pseudobulks`
#'   (named per state). When given, a gene whose parent contrast is unmeasurable is interpreted as
#'   "Not measurable" (unless it is expressed neither here nor in the parents: "Absent"), and unmeasurable
#'   sibling and child contrasts are not counted as calls. NULL (default) leaves the output unchanged.
#'
#' @return A tibble containing gene expression comparisons and interpretations.
#'
#' @details
#' The function performs the following steps:
#' 1. Identifies parent, sibling, and child states of the given cell state.
#' 2. Computes gene expression levels and significance for the cell state and its related states.
#' 3. Compares gene expression levels between the cell state and its parent, sibling, and child states.
#'    Several parents are combined and compared as their average (see `contrast_helper()`); siblings and
#'    children are compared one at a time.
#' 4. Interprets the gene expression patterns based on the comparisons.
#'
#' @examples
#' \dontrun{
#' compare_genes_in_cell_state(
#'   cell_state = "state1",
#'   state_graph = my_state_graph,
#'   estimate_matrix = my_estimate_matrix,
#'   stderr_matrix = my_stderr_matrix
#' )
#' }
#'
#' @import dplyr
#' @import tidyr
#' @import purrr
#' @import igraph
#' @import Matrix
#' @importFrom stats pnorm p.adjust
#' @export
compare_genes_in_cell_state <- function(cell_state,
                                        state_graph,
                                        estimate_matrix,
                                        stderr_matrix,
                                        n,
                                        state_term = "cell_group",
                                        log_fc_thresh = 1,
                                        abs_expr_thresh = 1e-3,
                                        sig_thresh = 0.05,
                                        cores = 1,
                                        expected_effect_mode_interval = c(-10, 10),
                                        cv_threshold = NULL,
                                        state_support = NULL) {
  parents <- get_parents(state_graph, cell_state) # igraph::neighbors(state_graph, cell_state, mode="in")
  parents <- intersect(parents, colnames(estimate_matrix))

  children <- get_children(state_graph, cell_state) # igraph::neighbors(state_graph, cell_state, mode="out")
  children <- intersect(children, colnames(estimate_matrix))

  siblings <- get_siblings(state_graph, cell_state) # igraph::neighbors(state_graph, parents, mode="out")
  siblings <- intersect(siblings, colnames(estimate_matrix))

  states_in_contrast <- c(cell_state, parents, children, siblings) %>% unique()

  message("      examining coefficients ", cell_state)

  expr_df <- tibble(gene_id = row.names(estimate_matrix))

  # if (is.null(ambient_estimate_matrix)) {

  # save the expr value
  expr_df$expr_self_est <- estimate_matrix[, cell_state]
  expr_df$expr_self_sd <- stderr_matrix[, cell_state]

  expr_df$expr_self <- pnorm(estimate_matrix[, cell_state] - log(abs_expr_thresh),
    sd = stderr_matrix[, cell_state], lower.tail = FALSE
  )

  expr_df$expr_self <- p.adjust(expr_df$expr_self, method = "BH") < sig_thresh
  genes_to_test <- expr_df$gene_id

  expr_df$expressed_in_parents <- NA
  expr_df$expressed_in_siblings <- NA
  expr_df$higher_than_parents <- NA
  expr_df$lower_than_parents <- NA
  expr_df$higher_than_all_siblings <- NA
  expr_df$lower_than_all_siblings <- NA
  expr_df$higher_than_siblings <- NA
  expr_df$lower_than_siblings <- NA
  expr_df$expressed_in_children <- NA
  expr_df$higher_than_all_children <- NA
  expr_df$lower_than_all_children <- NA
  expr_df$higher_than_children <- NA
  expr_df$lower_than_children <- NA


  if (length(parents) > 0) {
    # if (is.null(ambient_estimate_matrix)) {
    expressed_in_parents_mat <- pnorm(estimate_matrix[, parents, drop = F] - log(abs_expr_thresh),
      sd = stderr_matrix[, parents, drop = F], lower.tail = FALSE
    )
    expressed_in_parents_mat <- apply(expressed_in_parents_mat, 2, p.adjust, method = "BH")
    expressed_in_parents_mat <- expressed_in_parents_mat < sig_thresh
    expr_df$expressed_in_parents <- Matrix::rowSums(expressed_in_parents_mat) > 0

    cell_state_to_parents <- contrast_helper(cell_state, parents,
      PEM = estimate_matrix[genes_to_test, ],
      PSEM = stderr_matrix[genes_to_test, ],
      prefix = "cell_state_to_parents",
      ash.control = list(mode = expected_effect_mode_interval),
      cv_threshold = cv_threshold, 
      n = n, 
      abs_expr_thresh = abs_expr_thresh
    )


    parents_to_cell_state <- mirror_contrast(cell_state_to_parents, "cell_state_to_parents", "parents_to_cell_state")

    expr_df <- left_join(expr_df, cell_state_to_parents, by = c("gene_id" = "id"))
    expr_df <- left_join(
      expr_df,
      # FIXME this is to deal with the case where there is no ambient expression provided, columns are duplicated
      parents_to_cell_state %>% select(-c(effect_skew, log_mean_expression, coefficient_mode)),
      by = c("gene_id" = "id")
    )

    expr_df$higher_than_parents <- p.adjust(expr_df$cell_state_to_parents_p_value, method = "BH") < sig_thresh &
      expr_df$cell_state_to_parents_shrunken_lfc > log_fc_thresh

    expr_df$lower_than_parents <- p.adjust(expr_df$parents_to_cell_state_p_value, method = "BH") < sig_thresh &
      expr_df$parents_to_cell_state_shrunken_lfc > log_fc_thresh
  } else {
    expr_df$expressed_in_parents <- NA
    expr_df$expressed_in_siblings <- NA
    expr_df$higher_than_parents <- NA
    expr_df$lower_than_parents <- NA
    expr_df$higher_than_all_siblings <- NA
    expr_df$lower_than_all_siblings <- NA
    expr_df$higher_than_siblings <- NA
    expr_df$lower_than_siblings <- NA
    expr_df$expressed_in_children <- NA
    expr_df$higher_than_all_children <- NA
    expr_df$lower_than_all_children <- NA
    expr_df$higher_than_children <- NA
    expr_df$lower_than_children <- NA
  }

  if (length(siblings) > 0) {
    # if (is.null(ambient_estimate_matrix)) {
    expressed_in_siblings_mat <- pnorm(estimate_matrix[, siblings, drop = F] - log(abs_expr_thresh),
      sd = stderr_matrix[, siblings, drop = F], lower.tail = FALSE
    )
    expressed_in_siblings_mat <- apply(expressed_in_siblings_mat, 2, p.adjust, method = "BH")
    expressed_in_siblings_mat <- expressed_in_siblings_mat < sig_thresh
    expr_df$expressed_in_siblings <- Matrix::rowSums(expressed_in_siblings_mat) > 0

    siblings_contrasts <- lapply(siblings, function(sibling) {
      contrast_helper(cell_state, sibling,
        PEM = estimate_matrix[genes_to_test, ],
        PSEM = stderr_matrix[genes_to_test, ],
        prefix = "cell_state_to_sibling",
        ash.control = list(mode = expected_effect_mode_interval),
        cv_threshold = cv_threshold, 
        n = n, 
        abs_expr_thresh = abs_expr_thresh
      )
    })
    higher_than_siblings_mat <- lapply(siblings_contrasts, function(cell_state_to_sibling) {
      p.adjust(cell_state_to_sibling$cell_state_to_sibling_p_value) < sig_thresh &
        cell_state_to_sibling$cell_state_to_sibling_shrunken_lfc > log_fc_thresh
    })
    higher_than_siblings_mat <- do.call(cbind, higher_than_siblings_mat)
    names(higher_than_siblings_mat) <- siblings
    row.names(higher_than_siblings_mat) <- genes_to_test

    # the sibling-to-cell-state direction is the mirror of the contrast above (see mirror_contrast)
    lower_than_siblings_mat <- lapply(siblings_contrasts, function(x) {
      sibling_to_cell_state <- mirror_contrast(x, "cell_state_to_sibling", "sibling_to_cell_state")
      p.adjust(sibling_to_cell_state$sibling_to_cell_state_p_value) < sig_thresh &
        sibling_to_cell_state$sibling_to_cell_state_shrunken_lfc > log_fc_thresh
    })
    lower_than_siblings_mat <- do.call(cbind, lower_than_siblings_mat)
    names(lower_than_siblings_mat) <- siblings
    row.names(lower_than_siblings_mat) <- genes_to_test

    expr_df$higher_than_siblings <- left_join(expr_df,
      data.frame("higher_than_siblings" = Matrix::rowSums(higher_than_siblings_mat) > 0) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(higher_than_siblings.y)
    expr_df$lower_than_siblings <- left_join(expr_df,
      data.frame("lower_than_siblings" = Matrix::rowSums(lower_than_siblings_mat) > 0) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(lower_than_siblings.y)


    # change this to pairwise
    expr_df$higher_than_all_siblings <- left_join(expr_df,
      data.frame("higher_than_all_siblings" = Matrix::rowSums(higher_than_siblings_mat) == ncol(higher_than_siblings_mat)) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(higher_than_all_siblings.y)

    expr_df$lower_than_all_siblings <- left_join(expr_df,
      data.frame("lower_than_all_siblings" = Matrix::rowSums(lower_than_siblings_mat) == ncol(lower_than_siblings_mat)) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(lower_than_all_siblings.y)
  } else {
    expr_df$expressed_in_siblings <- NA
    expr_df$higher_than_all_siblings <- NA
    expr_df$lower_than_all_siblings <- NA
    expr_df$higher_than_siblings <- NA
    expr_df$lower_than_siblings <- NA
  }

  if (length(children) > 0) {
    # if (is.null(ambient_estimate_matrix)) {
    expressed_in_children_mat <- pnorm(estimate_matrix[, children, drop = F] - log(abs_expr_thresh),
      sd = stderr_matrix[, children, drop = F], lower.tail = FALSE
    )
    expressed_in_children_mat <- apply(expressed_in_children_mat, 2, p.adjust, method = "BH")
    expressed_in_children_mat <- expressed_in_children_mat < sig_thresh
    expr_df$expressed_in_children <- Matrix::rowSums(expressed_in_children_mat) > 0

    children_contrasts <- lapply(children, function(child) {
      contrast_helper(cell_state, child,
        PEM = estimate_matrix[genes_to_test, ],
        PSEM = stderr_matrix[genes_to_test, ],
        prefix = "cell_state_to_child",
        ash.control = list(mode = expected_effect_mode_interval),
        cv_threshold = cv_threshold, 
        n = n, 
        abs_expr_thresh = abs_expr_thresh
      )
    })
    higher_than_children_mat <- lapply(children_contrasts, function(cell_state_to_child) {
      p.adjust(cell_state_to_child$cell_state_to_child_p_value) < sig_thresh &
        cell_state_to_child$cell_state_to_child_shrunken_lfc > log_fc_thresh
    })
    higher_than_children_mat <- do.call(cbind, higher_than_children_mat)
    names(higher_than_children_mat) <- children
    row.names(higher_than_children_mat) <- genes_to_test

    # the child-to-cell-state direction is the mirror of the contrast above (see mirror_contrast)
    lower_than_children_mat <- lapply(children_contrasts, function(x) {
      child_to_cell_state <- mirror_contrast(x, "cell_state_to_child", "child_to_cell_state")
      p.adjust(child_to_cell_state$child_to_cell_state_p_value) < sig_thresh &
        child_to_cell_state$child_to_cell_state_shrunken_lfc > log_fc_thresh
    })
    lower_than_children_mat <- do.call(cbind, lower_than_children_mat)
    names(lower_than_children_mat) <- children
    row.names(lower_than_children_mat) <- genes_to_test

    expr_df$higher_than_children <- left_join(expr_df,
      data.frame("higher_than_children" = Matrix::rowSums(higher_than_children_mat) > 0) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(higher_than_children.y)
    expr_df$lower_than_children <- left_join(expr_df,
      data.frame("lower_than_children" = Matrix::rowSums(lower_than_children_mat) > 0) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(lower_than_children.y)


    expr_df$higher_than_all_children <- left_join(expr_df,
      data.frame("higher_than_all_children" = Matrix::rowSums(higher_than_children_mat) == ncol(higher_than_children_mat)) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(higher_than_all_children.y)

    expr_df$lower_than_all_children <- left_join(expr_df,
      data.frame("lower_than_all_children" = Matrix::rowSums(lower_than_children_mat) == ncol(lower_than_children_mat)) %>% tibble::rownames_to_column("gene_id"),
      by = "gene_id"
    ) %>%
      pull(lower_than_all_children.y)
  } else {
    expr_df$expressed_in_children <- NA
    expr_df$higher_than_all_children <- NA
    expr_df$lower_than_all_children <- NA
    expr_df$higher_than_children <- NA
    expr_df$lower_than_children <- NA
  }

  # Count gates (state_support given): a contrast the knockout gates call unmeasurable for a gene
  # carries no information. The parent contrast is recorded in parents_measurable and, when it is
  # unmeasurable, the interpretation becomes "Not measurable" (below). An unmeasurable sibling or
  # child contrast counts as not called, and "higher/lower than all" runs over the measurable ones
  # only (FALSE when none is). Expression in siblings/children is not a contrast and is unchanged,
  # so the interpretation tree takes the same branch it would without gates.
  expr_df$parents_measurable <- NA
  if (!is.null(state_support)) {
    g <- expr_df$gene_id
    if (length(parents) > 0) {
      expr_df$parents_measurable <- unname(state_contrast_measurable(state_support, cell_state, parents, g))
    }
    regate <- function(prefix, others, higher_mat, lower_mat) {
      ok <- matrix(vapply(others, function(o) state_contrast_measurable(state_support, cell_state, o, g), logical(length(g))),
                   nrow = length(g))
      n_ok <- rowSums(ok)
      hi <- rowSums(as.matrix(higher_mat) & ok); lo <- rowSums(as.matrix(lower_mat) & ok)
      expr_df[[paste0("higher_than_", prefix)]] <<- hi > 0
      expr_df[[paste0("lower_than_", prefix)]] <<- lo > 0
      expr_df[[paste0("higher_than_all_", prefix)]] <<- n_ok > 0 & hi == n_ok
      expr_df[[paste0("lower_than_all_", prefix)]] <<- n_ok > 0 & lo == n_ok
      expr_df[[paste0("n_", prefix, "_measurable")]] <<- n_ok
    }
    if (length(siblings) > 0) regate("siblings", siblings, higher_than_siblings_mat, lower_than_siblings_mat)
    if (length(children) > 0) regate("children", children, higher_than_children_mat, lower_than_children_mat)
  }

  expr_df <- expr_df %>% tidyr::nest(data = !gene_id)

  message("      interpreting patterns")
  interpret_expression_pattern <- function(pat_df) {
    if (pat_df$expr_self) {
      if (is.na(pat_df$expressed_in_parents)) {
        # no parents, therefore no siblings
        # return ("Maintained")
        if (is.na(pat_df$expressed_in_children)) {
          return("Maintained")
        } else {
          # no parent, but there are children
          if (pat_df$expressed_in_children == FALSE | pat_df$higher_than_all_children) {
            # Higher than parent, and higher than children
            return("Precursor-specific")
          } else if (pat_df$higher_than_children) {
            # no parent, higher than children
            return("Precursor-specific")
          } else if (pat_df$lower_than_children) {
            # no parent, but lower than children
            return("Precursor-depleted")
          } else { # no parent same as children
            return("Maintained")
          }
        }
      } else if (pat_df$expressed_in_parents) {
        # Expressed in self and parent
        if (is.na(pat_df$expressed_in_siblings)) {
          # Expressed in self and parent and there are no siblings
          if (pat_df$higher_than_parents) {
            if (is.na(pat_df$expressed_in_children)) {
              return("Upregulated")
            } else {
              # there are children
              if (pat_df$expressed_in_children == FALSE | pat_df$higher_than_all_children) {
                # Higher than parent, and higher than siblings
                return("Transiently upregulated")
              } else if (pat_df$lower_than_all_children) {
                # lower than children
                return("Increasingly upregulated")
              } else { # same as children
                return("Upregulated")
              }
            }
          } else if (pat_df$lower_than_parents) {
            if (is.na(pat_df$expressed_in_children)) {
              return("Downregulated")
            } else {
              # there are children
              # the mirror of the upregulated branch above (platt#85)
              if (pat_df$lower_than_all_children) {
                # Lower than parent, and lower than children: a dip that recovers
                return("Transiently downregulated")
              } else if (pat_df$expressed_in_children == FALSE | pat_df$higher_than_all_children) {
                # Lower than parent, and higher than children (or off in them): still falling
                return("Decreasingly downregulated")
              } else { # same as children
                return("Downregulated")
              }
            }
          } else {
            if (is.na(pat_df$expressed_in_children)) {
              return("Maintained")
            } else {
              # same as parent, and there are children
              if (pat_df$expressed_in_children == FALSE | pat_df$higher_than_all_children) {
                # Higher than parent, and higher than children
                return("Precursor-specific")
              } else if (pat_df$lower_than_all_children) {
                # no parent, but lower than children
                return("Precursor-depleted")
              } else { # no parent same as children
                return("Maintained")
              }
            }
          }
        } else {
          # Expressed in self and parent and there are siblings
          if (pat_df$higher_than_parents) {
            if (pat_df$expressed_in_siblings == FALSE | pat_df$higher_than_all_siblings) {
              # Higher than parent, and higher than siblings
              return("Specifically upregulated")
            } else if (pat_df$higher_than_siblings) {
              # Higher than parent, and higher than siblings
              return("Selectively upregulated")
            } else if (pat_df$lower_than_siblings) {
              # Higher than parent, but lower than siblings
              return("Upregulated")
            } else { # higher than parent, same as siblings
              return("Upregulated")
            }
          } else if (pat_df$lower_than_parents) {
            if (pat_df$expressed_in_siblings == TRUE & pat_df$lower_than_all_siblings) {
              # Lower than parent, and higher than siblings
              return("Specifically downregulated")
            } else if (pat_df$expressed_in_siblings == TRUE & pat_df$lower_than_siblings) {
              # Lower than parent, and higher than some siblings
              return("Selectively downregulated")
            } else { # lower than parent, same as or higher than siblings
              return("Downregulated")
            }
          } else { # same as parent
            if (pat_df$expressed_in_siblings == FALSE | pat_df$higher_than_all_siblings) {
              # Same as parent, and higher than all siblings
              return("Specifically maintained")
            } else if (pat_df$higher_than_siblings) {
              # Same as parent, and higher than some siblings
              return("Selectively maintained")
            } else if (pat_df$lower_than_all_siblings) {
              # Same as parent, but lower than siblings
              return("Maintained")
            } else { # same as parent, same as siblings
              return("Maintained")
            }
          }
        }
      } else {
        # expressed in self but not in parent
        if (is.na(pat_df$expressed_in_siblings)) {
          # Expressed in self, not in parent and there are no siblings
          if (pat_df$higher_than_parents) {
            return("Activated")
          } else if (pat_df$lower_than_parents) {
            return("Downregulated")
          } # shouldn't happen
          else {
            return("Activated")
          } # might happen if its above threshold but not significantly above parent (and parent is below thresh)
        } else {
          # expressed in self, not in parent, and there are siblings
          if (pat_df$higher_than_parents) { # Expressed in self and higher than parent and there are siblings
            if (pat_df$expressed_in_siblings == FALSE | pat_df$higher_than_all_siblings) {
              # Higher than parent, and higher than all siblings
              return("Specifically activated")
            } else if (pat_df$higher_than_siblings) {
              # Higher than parent, and higher than some siblings
              return("Selectively activated")
            } else if (pat_df$lower_than_all_siblings) {
              # Higher than parent (which is off), but lower than all siblings
              return("Activated")
            }
            if (pat_df$lower_than_siblings) {
              # Higher than parent (which is off), but lower than some siblings
              return("Activated")
            } else { # Higher than parent (which is off), same as siblings
              return("Activated")
            }
          } else if (pat_df$lower_than_parents) {
            # gene is expressed, lower in the parent (which is off)
            if (pat_df$higher_than_all_siblings) {
              # Lower than parent, and higher than all siblings
              return("Absent") # shouldn't happen
            } else if (pat_df$higher_than_siblings) {
              # Lower than parent, and higher than some siblings
              return("Absent") # shouldn't happen
            } else if (pat_df$lower_than_all_siblings) {
              # Lower than parent and  lower than all siblings
              return("Absent")
            } else if (pat_df$lower_than_siblings) {
              # Lower than parent and  lower than some siblings
              return("Absent")
            } else { # Lower than parent, same as siblings
              return("Absent")
            }
          } else { # same as parent (which is off)
            if (pat_df$higher_than_all_siblings) {
              # Same as parent, and higher than all siblings
              return("Absent")
            } else if (pat_df$higher_than_siblings) {
              # Same as parent, and higher than some siblings
              return("Absent")
            } else if (pat_df$lower_than_all_siblings) {
              # Same as parent, but lower than all siblings
              return("Absent")
            } else if (pat_df$lower_than_siblings) {
              # Same as parent, but lower than some siblings
              return("Absent")
            } else { # same as parent, same as siblings
              return("Absent")
            }
          }
        }
      }
      return("Expressed")
    } else {
      # Not expressed in self
      if (is.na(pat_df$expressed_in_parents)) {
        # no parents, therefore no siblings
        return("Absent")
      } else if (pat_df$expressed_in_parents) {
        # Not expressed in self, but expressed in parents
        if (is.na(pat_df$expressed_in_siblings)) {
          # Not expressed in self, expressed parent and there are no siblings
          if (pat_df$lower_than_parents) {
            return("Deactivated")
          } else {
            return("Absent")
          } # shouldn't happen
        } else {
          # Not expressed in self, expressed in parent and there are siblings
          if (pat_df$lower_than_parents) {
            # Lower than parent
            if (pat_df$lower_than_all_siblings) {
              # Lower than parent and  lower than siblings
              return("Specifically deactivated")
            } else if (pat_df$lower_than_siblings) {
              # Lower than parent and  lower than siblings
              return("Selectively deactivated")
            }
            return("Deactivated")
          } else {
            # Not expressed in self, not lower than parent
            return("Absent")
          }
        }
      } else {
        # Not expressed in self or parents
        return("Absent")
      }
      return("Absent")
    }
    return("Absent")
    # match_row = match(data.frame(t(pat_df)), data.frame(t(interp_table)))
    # interpetation[match_row]
  }
  # debug(interpret_expression_pattern)
  #
  expr_df <- expr_df %>% mutate(interpretation = purrr::map(.f = purrr::possibly(
    interpret_expression_pattern, NA_character_
  ), .x = data))
  expr_df <- expr_df %>% tidyr::unnest(interpretation)
  if (!is.null(state_support) && length(parents) > 0) {
    # The parent contrast decides every label except "Absent" (expressed neither here nor in the
    # parents); when it is unmeasurable, no such label can be claimed.
    d <- tidyr::unnest(dplyr::select(expr_df, gene_id, data), data)
    nm <- d$parents_measurable %in% FALSE & (d$expr_self %in% TRUE | d$expressed_in_parents %in% TRUE)
    expr_df$interpretation[match(d$gene_id[nm], expr_df$gene_id)] <- "Not measurable"
  }
  message("      completed ", cell_state)
  return(expr_df)
}



#' Calculate Overrepresented Genes in Pathways
#'
#' This function identifies overrepresented genes in pathways for a given cell state
#' based on differential expression analysis. It uses the `fgsea` package to perform
#' overrepresentation analysis (ORA) and collapses pathways to main pathways for clarity.
#'
#' @param degs_for_cell_state A data frame containing differential expression results
#'   for a specific cell state. It must include columns `interpretation_simple`
#'   (with values "Up", "Down", or "Maintained") and `gene_short_name`.
#' @param pathway_type A character string specifying the type of pathway analysis to perform.
#'   (Currently unused in the function but included for potential future use.)
#' @param pathway_df A data frame containing pathway information. It must include columns
#'   `gene_short_name` (gene names) and `gs_name` (pathway names).
#' @param gene_universe A character vector of all possible genes to consider in the analysis.
#'   If `NULL`, the universe is derived from the input data (`degs_for_cell_state`).
#' @param q_val_thresh A numeric value specifying the q-value threshold for significance.
#'   Default is 0.05.
#'
#' @return A data frame containing the results of the overrepresentation analysis (ORA),
#'   including the pathways and their significance. The results are filtered to include
#'   only main pathways for "Up" and "Down" genes.
#'
#' @details
#' The function splits the input pathways into gene sets and performs ORA separately
#' for "Up" and "Down" genes. It uses the `fgsea::fora` function for ORA and
#' `fgsea::collapsePathwaysORA` to collapse pathways to main pathways. The results
#' are combined and returned as a single data frame.
#'
#' @import dplyr
#' @import fgsea
#' @export
calc_overrep_genes <- function(degs_for_cell_state,
                               pathway_type,
                               pathway_df,
                               gene_universe = NULL,
                               q_val_thresh = 0.05) {
  up_genes <- degs_for_cell_state %>%
    filter(interpretation_simple == "Up") %>%
    pull(gene_short_name) %>%
    unique()
  down_genes <- degs_for_cell_state %>%
    filter(interpretation_simple == "Down") %>%
    pull(gene_short_name) %>%
    unique()
  maint_genes <- degs_for_cell_state %>%
    filter(interpretation_simple == "Maintained") %>%
    pull(gene_short_name) %>%
    unique()
  if (is.null(gene_universe)) {
    gene_universe <- unique(c(up_genes, down_genes, maint_genes))
  } else {
    gene_universe <- unique(c(up_genes, down_genes, gene_universe))
  }


  gene_set_list <- split(x = pathway_df$gene_short_name, f = pathway_df$gs_name)
  up_fora_res <- NULL
  if (length(up_genes) > 1) {
    # print (head(gene_set_list))
    # print (head(up_genes))
    # print (head(gene_universe))
    up_fora_res <- fgsea::fora(gene_set_list, genes = up_genes, universe = gene_universe)
    up_fora_res$interpretation_simple <- "Up"
    up_fora_res <- up_fora_res[up_fora_res$padj < q_val_thresh,]
    if (nrow(up_fora_res) > 0) {
      up_fora_res_collapsed <- fgsea::collapsePathwaysORA(up_fora_res[order(up_fora_res$pval),],
        gene_set_list,
        genes = up_genes,
        universe = gene_universe
      )
      if (length(up_fora_res_collapsed$mainPathways) > 0) {
        up_fora_res <- up_fora_res[up_fora_res$pathway %in% up_fora_res_collapsed$mainPathways,]
      }
    }
  }

  down_fora_res <- NULL
  if (length(down_genes) > 0) {
    # print (head(gene_set_list))
    # print (head(down_genes))
    # print (head(gene_universe))
    down_fora_res <- fgsea::fora(gene_set_list, genes = down_genes, universe = gene_universe)
    down_fora_res$interpretation_simple <- "Down"
    down_fora_res <- down_fora_res[down_fora_res$padj < q_val_thresh,]
    if (nrow(down_fora_res) > 0) {
      down_fora_res_collapsed <- fgsea::collapsePathwaysORA(down_fora_res[order(down_fora_res$pval),],
        gene_set_list,
        genes = down_genes,
        universe = gene_universe
      )
      if (length(down_fora_res_collapsed$mainPathways) > 0) {
        down_fora_res <- down_fora_res[down_fora_res$pathway %in% down_fora_res_collapsed$mainPathways,]
      }
    }
  }

  fora_res <- bind_rows(up_fora_res, down_fora_res)
  fora_res <- fora_res %>% relocate(interpretation_simple)

  return(fora_res)
}


#' Calculate Graph Overrepresented Genes
#'
#' This function calculates overrepresented pathways for genes in a given dataset,
#' grouped by cell state. It processes the input data, simplifies gene interpretation,
#' and computes overrepresented pathways for each cell state.
#'
#' @param ref_degs A data frame containing reference differentially expressed genes (DEGs).
#'   It should include columns such as `cell_state`, `gene_short_name`, `gene_id`,
#'   and `interpretation`. If the data frame contains a `gene_class_scores` column,
#'   it will be unnested.
#' @param pathway_type A character vector specifying the type of pathways to analyze.
#'   Options are `"GO:BP"` (Biological Process) or `"GO:MF"` (Molecular Function).
#'   Defaults to `c("GO:BP", "GO:MF")`.
#' @param species A character string specifying the species for pathway analysis.
#'   Defaults to `"Danio rerio"`.
#'
#' @return A nested data frame where each row corresponds to a cell state, and the
#'   `overrep_pathways` column contains the overrepresented pathways for that cell state.
#'
#' @details The function simplifies the `interpretation` column into categories
#'   (`"Up"`, `"Down"`, `"Maintained"`, or retains the original value if none match).
#'   It then groups the data by `cell_state` and calculates overrepresented pathways
#'   using the `calc_overrep_genes` function.
#'
#' @examples
#' # Example usage:
#' ref_degs <- data.frame(
#'   cell_state = c("State1", "State2"),
#'   gene_short_name = c("GeneA", "GeneB"),
#'   gene_id = c("ID1", "ID2"),
#'   interpretation = c("Upregulated", "Downregulated")
#' )
#' result <- calc_graph_overrep_genes(ref_degs, pathway_type = "GO:BP", species = "Danio rerio")
#'
#' @import dplyr
#' @import tidyr
#' @import purrr
#'
#' @export
calc_graph_overrep_genes <- function(ref_degs,
                                     pathway_type = c("GO:BP", "GO:MF"),
                                     species = "Danio rerio") {
  pathway_type <- match.arg(pathway_type)
  
  gene_set =  msigdbr::msigdbr(species = species, subcategory = pathway_type)
  gene_set_df = gene_set %>% dplyr::distinct(gs_name, gene_short_name=gene_symbol) %>% as.data.frame()
  

  if ("gene_class_scores" %in% colnames(ref_degs)) {
    ref_degs <- ref_degs %>% tidyr::unnest(gene_class_scores)
  }

  deg_nested_df <- ref_degs %>%
    select(cell_state, gene_short_name, gene_id, interpretation) %>%
    mutate(interpretation_simple = case_when(
      NA ~ NA,
      interpretation %in% c(
        "Upregulated",
        "Activated",
        "Selectively upregulated",
        "Specifically upregulated",
        "Increasingly upregulated",
        "Transiently upregulated",
        "Precursor-depleted"
      ) ~ "Up",
      interpretation %in% c(
        "Downregulated",
        "Deactivated",
        "Selectively downregulated",
        "Specifically downregulated",
        "Decreasingly downregulated",
        "Transiently downregulated",
        "Precursor-specific"
      ) ~ "Down",
      interpretation %in% c(
        "Maintained",
        "Specifically maintained",
        "Selectively maintained"
      ) ~ "Maintained",
      TRUE ~ interpretation
    )) %>%
    group_by(cell_state) %>%
    tidyr::nest()

  graph_degs_overrep_pathways <- deg_nested_df %>%
    mutate(overrep_pathways = purrr::map(
      .f = purrr:::possibly(calc_overrep_genes, NA_character_),
      .x = data,
      pathway_type = pathway_type,
      pathway_df = gene_set_df
    ))

  return(graph_degs_overrep_pathways)
}
