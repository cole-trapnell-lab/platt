# function to split genes up

#' Fit per-state GLMs on pseudobulked CCS data
#'
#' Builds pseudobulks for the requested cell groups and fits a GLM per gene,
#' returning coefficient matrices suitable for downstream DEG scoring.
#'
#' @param ccs A CCS object to pseudobulk.
#' @param cell_groups Character vector of cell groups to include.
#' @param genes_to_test Optional integer indices of genes to keep.
#' @param group_nodes_by Optional column name to group states by.
#' @param assembly_group Optional assembly group filter (currently unused).
#' @param gene_ids Optional character vector of gene IDs to keep.
#' @param min_samples_detected Minimum number of samples a gene must be detected in.
#' @param min_cells_per_pseudobulk Minimum cells per pseudobulk to retain.
#' @param nuisance_model_formula_str Nuisance formula string (without response).
#' @param abs_expr_thresh Absolute expression threshold for shrinkage.
#' @param cores Number of cores for model fitting.
#' @param fit_method "closed_form" (default) computes the ~ 0 + cell_group fit directly when there is no
#'   nuisance term (identical to the monocle fit; see `closed_form_state_coefficients()`); "monocle" always
#'   calls `monocle3::fit_models()`. With a nuisance term the monocle fit is used either way.
#'
#' @return A list-like object from `collect_coefficients_for_shrinkage()` that
#'   includes coefficient and standard error matrices.
compute_glm <- function(ccs,
                        cell_groups,
                        genes_to_test = NULL,
                        group_nodes_by = NULL,
                        assembly_group = NULL,
                        gene_ids = NULL,
                        min_samples_detected = 10,
                        min_cells_per_pseudobulk = 10,
                        nuisance_model_formula_str = "0",
                        abs_expr_thresh = 0.1,
                        cores = 1,
                        fit_method = c("closed_form", "monocle")) {
  fit_method <- match.arg(fit_method)
  
  if (is.null(group_nodes_by)) {
    pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, cell_agg_fun = "sum")
    state_term <- "cell_group"
  } else {
    pb_cds <- hooke:::pseudobulk_ccs_for_states(ccs, state_col = group_nodes_by, cell_agg_fun = "sum")
    state_term <- group_nodes_by
  }

  if (is.null(gene_ids) == FALSE) {
    pb_cds <- pb_cds[intersect(rownames(pb_cds), gene_ids), ]
  }

  pb_cds <- pb_cds[, colData(pb_cds)$cell_group %in% cell_groups]

  # expr_over_thresh = threshold_expression_matrix(normalized_counts(pb_cds, "size_only", pseudocount = 0), ...)
  
  if (is.null(genes_to_test)) {
    expr_over_thresh <- monocle3::normalized_counts(pb_cds, "size_only", pseudocount = 0)
    genes_to_test <- which(Matrix::rowSums(expr_over_thresh) >= min_samples_detected)
  }
  
  pb_cds <- pb_cds[genes_to_test, ]
  
  pseudobulks_to_test <- which(colData(pb_cds)$num_cells_in_group >= min_cells_per_pseudobulk)

  message("fitting regression models")
  pb_cds <- pb_cds[, pseudobulks_to_test]

  colData(pb_cds)$Size_Factor <- colData(pb_cds)$num_cells_in_group

  full_model_str <- paste0("~ 0 + cell_group")
  nuisance_model_formula_str <- stringr::str_replace_all(nuisance_model_formula_str, "~", "")

  if (nuisance_model_formula_str != "0") {
    full_model_str <- paste0(full_model_str, " + ", nuisance_model_formula_str)
  }

  if (fit_method == "closed_form" && nuisance_model_formula_str == "0") {
    # ~ 0 + cell_group alone: the closed form of the same quasi-Poisson fit (see closed_form_state_coefficients)
    pb_coeffs <- closed_form_state_coefficients(pb_cds, term = "cell_group", abs_expr_thresh = abs_expr_thresh)
  } else {
    pb_group_models <- monocle3::fit_models(pb_cds,
      model_formula_str = full_model_str,
      cores = cores
    ) %>% dplyr::select(gene_short_name, id, model, model_summary, status)

    message("      collecting coefficients")

    pb_coeffs <- collect_coefficients_for_shrinkage(pb_cds, pb_group_models, abs_expr_thresh, term_to_keep = "cell_group")
    rm(pb_group_models)
  }

  return(pb_coeffs)
}

#' Combine gene model coefficient matrices
#'
#' Merges coefficients and unscaled standard errors across multiple model
#' batches into a single tibble with matrix columns.
#'
#' @param gene_model_list List of objects containing `coefficients` and
#'   `stdev.unscaled` matrices.
#'
#' @return A tibble with `coefficients` and `stdev.unscaled` matrix columns.
combine_gene_models <- function(gene_model_list) {
  
  pb_coeffs <- tibble(
    coefficients = do.call(cbind, map(gene_model_list, ~ .x$coefficients)),
    stdev.unscaled = do.call(cbind, map(gene_model_list, ~ .x$stdev.unscaled)),
    # sigma = unlist(map(coefs_list, ~ .x$sigma)),
    # df.residual = unlist(map(coefs_list, ~ .x$df.residual)),
    # trend = unlist(map(coefs_list, ~ .x$trend)),
    # est_dispersion = unlist(map(coefs_list, ~ .x$est_dispersion)),
    # disp_fit = unlist(map(coefs_list, ~ .x$disp_fit))
  )
  
  return(pb_coeffs)
  
}

#' Classify gene expression patterns across states
#'
#' Scores and classifies genes per cell state using a state transition graph
#' and coefficient matrices from pseudobulk GLMs.
#'
#' @param state_graph State transition graph (igraph).
#' @param pb_coeffs Output from `compute_glm()`, including coefficient matrices.
#' @param pb_cds Pseudobulked CDS used for model fitting.
#' @param states_to_assess Optional vector of states to evaluate.
#' @param state_term Column/term name identifying states in the model.
#' @param log_fc_thresh Log fold-change threshold for class assignment.
#' @param abs_expr_thresh Absolute expression threshold for filtering.
#' @param cv_threshold Coefficient of variation threshold for filtering.
#' @param sig_thresh Significance threshold for class assignment.
#' @param cores Number of cores for scoring.
#' @param ccs Optional cell count set `pb_cds` was built from. When given, Platt's knockout count gates
#'   are applied to every contrast (see `compare_genes_in_cell_state()`): cells detecting each gene, embryos,
#'   cells and pseudobulks per state come from `state_support_from_ccs()`. NULL leaves the output unchanged.
#' @param min_cells_per_pseudobulk Pseudobulks below this many cells are left out of the gate inputs, as
#'   `compute_glm()` leaves them out of the fit (default 10, its default).
#'
#' @return A tibble of per-state gene class scores, nested by cell state.
classify_gene_patterns <- function(state_graph,
                                   pb_coeffs,
                                   pb_cds,
                                   states_to_assess = c(),
                                   state_term = "cell_group",
                                   log_fc_thresh = 1,
                                   abs_expr_thresh = 1e-3,
                                   cv_threshold = 100,
                                   sig_thresh = 0.05,
                                   cores = 1,
                                   ccs = NULL,
                                   min_cells_per_pseudobulk = 10) {
  
  n <- dim(pb_cds)[2]
  # Platt's knockout count gates for every contrast (see compare_genes_in_cell_state), when the cell
  # count set is given; their inputs come from the pseudobulks the fit used
  state_support <- if (is.null(ccs)) NULL else
    state_support_from_ccs(ccs, pb_cds, genes = rownames(pb_coeffs$coefficients), state_term = state_term,
                           min_cells_per_pseudobulk = min_cells_per_pseudobulk)
  if (length(states_to_assess) == 0) {
    states_to_assess <- unlist(igraph::V(state_graph)$name)
  } else {
    states_to_assess <- intersect(unlist(states_to_assess), unlist(igraph::V(state_graph)$name))
  }
  cell_states <- tidyr::tibble(cell_state = states_to_assess)

  cell_states <- cell_states %>%
    dplyr::mutate(gene_classes = purrr::map(
      .f = purrr::possibly(compare_genes_in_cell_state, NA_real_),
      .x = cell_state,
      state_graph = state_graph,
      estimate_matrix = pb_coeffs$coefficients,
      stderr_matrix = pb_coeffs$stdev.unscaled,
      state_term = state_term,
      log_fc_thresh = log_fc_thresh,
      abs_expr_thresh = abs_expr_thresh,
      cv_threshold = cv_threshold,
      n = n,
      sig_thresh = sig_thresh,
      cores = cores,
      state_support = state_support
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
    dplyr::select(-gene_classes)

  cell_states <- cell_states %>%
    tidyr::unnest(gene_class_scores) %>%
    dplyr::left_join(
      rowData(pb_cds) %>% as.data.frame() %>% dplyr::select(id, gene_short_name),
      by = c("gene_id" = "id")
    ) %>%
    dplyr::group_by(cell_state) %>%
    tidyr::nest() %>%
    dplyr::rename(gene_class_scores = data)

  return(cell_states)
}

#' Closed-form per-state quasi-Poisson fit (the fast path for ~ 0 + cell_group)
#'
#' For a one-factor design with no nuisance terms, `monocle3::fit_models(~ 0 + <term>)` (speedglm
#' quasi-Poisson, offset log Size_Factor) followed by `collect_coefficients_for_shrinkage()` has a
#' closed form, computed here directly instead of one IRLS fit per gene:
#'   coefficient(g, c)  = log(sum of counts in c / sum of Size_Factor in c)
#'   dispersion(g)      = Pearson statistic over all pseudobulks / (pseudobulks - groups)
#'   mean_expr(g)       = mean fitted value over pseudobulks (the dispersion trend's covariate)
#'   disp_fit(g)        = the same GAM of log dispersion on log mean_expr
#'   std error(g, c)    = sqrt(disp_fit(g) / sum of counts in c)
#' A group with no counts for a gene (where speedglm diverges to an arbitrarily low coefficient with
#' a huge standard error) gets `log(abs_expr_thresh) - 20` and an infinite standard error; both put it
#' on contrast_helper's high-CV branch, as the fitted values do. When several states are combined
#' (a state's parents), such a group adds nothing to the total or its standard error (see
#' `combine_log_states()`), as the fitted values' negligible weight does.
#'
#' With `batch_col` the model gains a fixed collection-batch term; see `closed_form_batch_coefficients()`.
#'
#' @param cds pseudobulk cell_data_set with `Size_Factor` and the grouping column set.
#' @param term grouping column (the model's only factor).
#' @param abs_expr_thresh as in `collect_coefficients_for_shrinkage()`.
#' @param batch_col optional colData column holding each pseudobulk's collection batch. `NULL` (default):
#'   no batch term.
#' @param control_level the control level of `term` (the pipeline relabels every control id to "Control").
#' @return the same structure as `collect_coefficients_for_shrinkage()`.
#' @keywords internal
closed_form_state_coefficients <- function(cds, term = "cell_group", abs_expr_thresh = 1e-3,
                                           batch_col = NULL, control_level = "Control") {
  if (!is.null(batch_col))
    return(closed_form_batch_coefficients(cds, term = term, batch_col = batch_col,
                                          control_level = control_level, abs_expr_thresh = abs_expr_thresh))
  Y <- methods::as(SingleCellExperiment::counts(cds), "CsparseMatrix")
  sf <- SummarizedExperiment::colData(cds)$Size_Factor
  grp <- factor(SummarizedExperiment::colData(cds)[[term]])
  n <- ncol(Y); p <- nlevels(grp)
  A <- Matrix::sparseMatrix(i = seq_len(n), j = as.integer(grp), x = 1, dims = c(n, p), dimnames = list(NULL, levels(grp)))
  K <- as.matrix(Y %*% A)                                               # genes x groups: summed counts
  O <- Matrix::colSums(A * sf)                                          # per-group summed Size_Factor
  S2 <- as.matrix((Y^2) %*% (A / sf))                                   # sum over a group's pseudobulks of y^2 / sf
  rate <- sweep(K, 2, O, "/")
  pos <- K > 0
  chi <- rowSums(ifelse(pos, S2 / rate, 0)) - rowSums(K)               # Pearson: sum y^2/mu - 2 sum y + sum mu, sum mu = sum y
  df <- n - p
  dispersion <- chi / df
  mean_expr <- rowSums(K) / n
  gam_df <- data.frame(dispersion = dispersion, mean_expr = mean_expr)
  # genes with no counts at all here have no dispersion to fit (their standard errors are infinite)
  okg <- is.finite(log(gam_df$dispersion)) & is.finite(log(gam_df$mean_expr))
  has_counts <- mean_expr > 0
  disp_fit <- ifelse(is.finite(dispersion) & dispersion > 0, dispersion, 1)
  fit <- tryCatch(mgcv::gam(log(dispersion) ~ s(log(mean_expr), bs = "cs"), data = gam_df[okg, ]),
                  error = function(e) { message("dispersion GAM failed, using raw dispersion; reason: ", e$message); NULL })
  if (!is.null(fit)) disp_fit[has_counts] <- as.numeric(exp(stats::predict(fit, newdata = gam_df[has_counts, , drop = FALSE])))
  coefficients <- ifelse(pos, log(rate), log(abs_expr_thresh) - 20)
  stderr <- ifelse(pos, sqrt(disp_fit / K), Inf)
  dimnames(coefficients) <- dimnames(stderr) <- list(rownames(Y), levels(grp))
  tibble::tibble(coefficients = coefficients, stdev.unscaled = stderr, sigma = dispersion,
                 df.residual = rep(df, nrow(Y)), trend = mean_expr, est_dispersion = dispersion, disp_fit = disp_fit)
}

# The pseudobulks' collection batches and the batches holding both sides of a one-perturbation contrast.
# NULL unless `term` has exactly the control level and one other level. Stops if a pseudobulk has no batch.
.contrast_batch_parts <- function(cds, term = "perturbation", batch_col, control_level = "Control") {
  cd <- SummarizedExperiment::colData(cds)
  if (!batch_col %in% colnames(cd))
    stop("collection batch term: column '", batch_col, "' is not in the pseudobulks' colData")
  grp <- as.character(cd[[term]]); bt <- as.character(cd[[batch_col]])
  if (anyNA(bt)) stop("collection batch term: ", sum(is.na(bt)), " pseudobulk(s) have no '", batch_col, "'")
  lv <- levels(factor(cd[[term]])); oth <- setdiff(lv, control_level)
  if (!(control_level %in% lv) || length(oth) != 1) return(NULL)
  isc <- grp == oth
  shared <- sort(intersect(unique(bt[isc]), unique(bt[!isc])))
  list(grp = grp, bt = bt, isc = isc, lv = lv, oth = oth, shared = shared)
}

#' Closed-form quasi-Poisson fit of `~ 0 + perturbation + <batch>` for one perturbation against controls
#'
#' Model, per gene: log E[y_j] = log Size_Factor_j + beta_{pert(j)} + gamma_{batch(j)}, Pearson dispersion.
#' With one perturbation level c and the controls k, the fit depends only on the per-(level, batch) sums of
#' counts K and Size_Factor O:
#' * a batch holding only controls (or only c) has its own gamma, is fitted exactly and informs the
#'   dispersion only;
#' * theta = beta_c - beta_k is the common rate ratio over the shared batches C' (those holding both c and
#'   controls): sum over b in C' of mu_cb = K_c(C'), with mu_cb = T_b O_cb e^theta / (O_cb e^theta + O_kb)
#'   and T_b = K_cb + K_kb (closed form for one batch; Newton for several, over all genes at once);
#' * Var(theta) = phi / I, with I = sum over b in C' of mu_cb mu_kb / T_b (the batch terms profiled out);
#' * dispersion = Pearson statistic over all pseudobulks / (pseudobulks - batches present - 1), then the same
#'   GAM trend as `closed_form_state_coefficients()`.
#'
#' The output keeps contrast_helper's per-level interface, so its quadrature sum gives Var(theta) exactly:
#' level c is log(K_c(C') / O_c(C')) with se^2 = disp_fit / K_c(C'); the control level is level c minus
#' theta (the control rate standardised to c's batches), with se^2 = disp_fit (1 / I - 1 / K_c(C')). A side
#' with no counts in C' gets the empty-level code (log(abs_expr_thresh) - 20, infinite standard error).
#' Genes with no counts in C' on either side, and every gene of a cell type with no shared batch, carry no
#' information about the contrast. They take the fit without the batch term (left empty on both sides, each
#' side would be floored to a different value by contrast_helper and all of them would share one nonzero
#' effect that moves the centring), and `annotate_empirical_fdr_model()` marks them untested
#' (`no_shared_batch_umis`) from the `n_shared_batches` / `umi_*_shared` columns the DEG table carries.
#'
#' With `embryo_se` (default) the standard error is the embryo-based one: Var(theta) = rho_post phi / I, rho_post
#' measured from how the effect moves between embryo pseudobulks in C' (see `.embryo_se_ratio()`); both levels'
#' standard errors are scaled by sqrt(rho_post), so their quadrature sum carries it.
#'
#' @inheritParams closed_form_state_coefficients
#' @param embryo_se Use the embryo-based standard error (default `TRUE`); `FALSE` keeps sqrt(phi / I).
#' @return the same structure as `closed_form_state_coefficients()`.
#' @keywords internal
closed_form_batch_coefficients <- function(cds, term = "perturbation", batch_col, control_level = "Control",
                                           abs_expr_thresh = 1e-3, embryo_se = TRUE) {
  pp <- .contrast_batch_parts(cds, term, batch_col, control_level)
  if (is.null(pp))
    stop("collection batch term: expected the levels ", control_level, " + one perturbation; got ",
         paste(levels(factor(SummarizedExperiment::colData(cds)[[term]])), collapse = "/"))
  pooled <- function() closed_form_state_coefficients(cds, term = term, abs_expr_thresh = abs_expr_thresh)
  Y <- methods::as(SingleCellExperiment::counts(cds), "CsparseMatrix")
  sf <- SummarizedExperiment::colData(cds)$Size_Factor
  n <- ncol(Y); G <- nrow(Y)
  cell <- factor(paste(ifelse(pp$isc, "c", "k"), pp$bt, sep = "|"))
  A <- Matrix::sparseMatrix(i = seq_len(n), j = as.integer(cell), x = 1, dims = c(n, nlevels(cell)),
                            dimnames = list(NULL, levels(cell)))
  K <- as.matrix(Y %*% A); O <- Matrix::colSums(A * sf); S2 <- as.matrix((Y^2) %*% (A / sf))
  rate <- sweep(K, 2, O, "/")                                           # exact per-cell rates outside C'
  ic <- match(paste("c", pp$shared, sep = "|"), levels(cell)); ik <- match(paste("k", pp$shared, sep = "|"), levels(cell))
  ident <- length(pp$shared) > 0
  KcS <- if (ident) rowSums(K[, ic, drop = FALSE]) else rep(0, G)
  KkS <- if (ident) rowSums(K[, ik, drop = FALSE]) else rep(0, G)
  theta <- rep(NA_real_, G); I <- rep(NA_real_, G)
  fin <- KcS > 0 & KkS > 0
  if (any(fin)) {
    Oc <- O[ic]; Ok <- O[ik]; Tm <- K[fin, ic, drop = FALSE] + K[fin, ik, drop = FALSE]
    th <- log(KcS[fin] / sum(Oc)) - log(KkS[fin] / sum(Ok))              # exact when |C'| = 1
    OkM <- matrix(Ok, nrow(Tm), length(Ok), byrow = TRUE)
    for (it in 1:200) {
      Ec <- outer(exp(th), Oc); D <- Ec + OkM; muc <- Tm * Ec / D
      f <- rowSums(muc) - KcS[fin]; Ii <- rowSums(muc * OkM / D)
      st <- pmax(pmin(f / Ii, 1), -1); st[!is.finite(st)] <- 0; th <- th - st
      if (max(abs(st)) < 1e-10) break
    }
    Ec <- outer(exp(th), Oc); D <- Ec + OkM; a <- Tm / D
    rate[fin, ik] <- a; rate[fin, ic] <- a * exp(th)                     # rows = genes: exp(th) recycles down columns
    theta[fin] <- th; I[fin] <- rowSums((a * Ec) * (a * OkM) / pmax(Tm, 1e-300))
  }
  # Pearson: sum y^2 / mu - sum y (each level-batch cell's fitted total equals its observed total or, within C',
  # each batch's pair total, so sum mu = sum y)
  chi <- rowSums(ifelse(rate > 0, S2 / rate, 0)) - rowSums(K)
  df <- n - (length(unique(pp$bt)) + as.integer(ident))
  dispersion <- chi / df
  mean_expr <- rowSums(K) / n
  gam_df <- data.frame(dispersion = dispersion, mean_expr = mean_expr)
  okg <- is.finite(log(gam_df$dispersion)) & is.finite(log(gam_df$mean_expr))
  has_counts <- mean_expr > 0
  disp_fit <- ifelse(is.finite(dispersion) & dispersion > 0, dispersion, 1)
  fit <- tryCatch(mgcv::gam(log(dispersion) ~ s(log(mean_expr), bs = "cs"), data = gam_df[okg, ]),
                  error = function(e) { message("dispersion GAM failed, using raw dispersion; reason: ", e$message); NULL })
  if (!is.null(fit)) disp_fit[has_counts] <- as.numeric(exp(stats::predict(fit, newdata = gam_df[has_counts, , drop = FALSE])))
  empty <- log(abs_expr_thresh) - 20
  OcS <- if (ident) sum(O[ic]) else NA_real_; OkV <- if (ident) O[ik] else numeric(0)
  coef_c <- ifelse(KcS > 0, log(KcS / OcS), empty); se_c <- ifelse(KcS > 0, sqrt(disp_fit / KcS), Inf)
  coef_k <- rep(empty, G); se_k <- rep(Inf, G)
  coef_k[fin] <- coef_c[fin] - theta[fin]
  se_k[fin] <- sqrt(disp_fit[fin] * pmax(1 / I[fin] - 1 / KcS[fin], 0))
  ko <- KcS == 0 & KkS > 0                                               # c empty in C': control rate at c's exposure
  if (any(ko)) {
    std <- as.vector(K[ko, ik, drop = FALSE] %*% (O[ic] / OkV)) / OcS
    coef_k[ko] <- log(std); se_k[ko] <- sqrt(disp_fit[ko] / KkS[ko])
  }
  coefficients <- cbind(coef_c, coef_k); stderr <- cbind(se_c, se_k)
  colnames(coefficients) <- colnames(stderr) <- c(pp$oth, control_level)
  noinfo <- if (ident) KcS == 0 & KkS == 0 else rep(TRUE, G)
  if (any(noinfo)) {
    po <- pooled()
    stopifnot(is.null(rownames(po$coefficients)) || identical(rownames(po$coefficients), rownames(Y)),
              all(c(pp$oth, control_level) %in% colnames(po$coefficients)))
    coefficients[noinfo, ] <- po$coefficients[noinfo, c(pp$oth, control_level), drop = FALSE]
    stderr[noinfo, ] <- po$stdev.unscaled[noinfo, c(pp$oth, control_level), drop = FALSE]
  }
  if (embryo_se) {
    es <- .embryo_se_ratio(Y, sf, pp, disp_fit)
    stderr <- stderr * sqrt(es$rho_post)                                # both levels: the quadrature sum scales by rho_post
  }
  coefficients <- coefficients[, pp$lv, drop = FALSE]; stderr <- stderr[, pp$lv, drop = FALSE]
  rownames(coefficients) <- rownames(stderr) <- rownames(Y)
  tibble::tibble(coefficients = coefficients, stdev.unscaled = stderr, sigma = dispersion,
                 df.residual = rep(df, G), trend = mean_expr, est_dispersion = dispersion, disp_fit = disp_fit)
}

#' Embryo-based standard error of the collection-term fit's effect
#'
#' The fit's standard error, sqrt(phi / I), assumes every embryo pseudobulk's variance is phi times its mean,
#' phi the dispersion trend. This measures instead how much theta's estimate moves from embryo to embryo
#' (a sandwich, or robust, variance) over the pseudobulks in the shared collections C', and returns the
#' factor rho_post by which the variance is scaled.
#'
#' Per pseudobulk j in collection b: mu_j = Size_Factor_j x the fitted rate; r_j = y_j - mu_j; its weight in
#' theta's score once the collection terms are profiled out, c_j = 1[j in the perturbation] - w_b with
#' w_b = mu_cb / T_b; its leverage h_j = mu_j / T_b + c_j^2 mu_j / I. Then V = sum_j c_j^2 r_j^2 / (1 - h_j)^2 / I^2
#' (leverage-corrected, HC3; without the correction a collection holding one embryo of a group, which fits
#' itself, collapses the sum) and rho = V / (phi / I), which is 1 when the pooled-count formula is right.
#' With few embryos rho is noisy, so it is moderated toward the cell type's typical value with limma's
#' empirical Bayes rule: `limma::fitFDist(rho, df1 = n - |C'| - 1)` gives s0 and d0, and
#' rho_post = (df1 rho + d0 s0) / (df1 + d0). A gene with any pseudobulk at h_j > 0.99, or with rho
#' undefined, takes rho_post = max(1, s0) (the sum without those pseudobulks can understate the spread).
#' rho is undefined in particular for a gene with no counts at all in one of the shared collections (its
#' leverage there is 0 / 0): in the GAP16 evaluation that was 8-24% of a crispant's tested genes with counts
#' in both groups, nearly all with under ~10 UMIs. Genes with no counts in C' on one side or both, and every
#' gene of a cell type with fewer than 50 genes to moderate over or no residual degrees of freedom, keep
#' rho_post = 1.
#'
#' @param Y genes x pseudobulks counts (sparse).
#' @param sf pseudobulk Size_Factor.
#' @param pp `.contrast_batch_parts()` output.
#' @param disp_fit the dispersion trend per gene.
#' @return list: `rho_post` (per gene, used), `rho` (raw ratio, NA where not used), `dropped` (pseudobulks
#'   at h > 0.99 per gene), `prior_df` (d0), `prior_scale` (s0), `df`.
#' @keywords internal
.embryo_se_ratio <- function(Y, sf, pp, disp_fit) {
  G <- nrow(Y); rho <- rep(NA_real_, G); post <- rep(1, G); dropped <- rep(0L, G)
  d0 <- NA_real_; s0 <- NA_real_; dfs <- NA_real_
  out <- function() list(rho_post = post, rho = rho, dropped = dropped, prior_df = d0, prior_scale = s0, df = dfs)
  if (!length(pp$shared)) return(out())
  inC <- pp$bt %in% pp$shared; Yc <- Y[, inC, drop = FALSE]; sfc <- sf[inC]; nC <- sum(inC)
  cell <- factor(paste(ifelse(pp$isc[inC], "c", "k"), pp$bt[inC], sep = "|"))
  A <- Matrix::sparseMatrix(i = seq_len(nC), j = as.integer(cell), x = 1, dims = c(nC, nlevels(cell)),
                            dimnames = list(NULL, levels(cell)))
  K <- as.matrix(Yc %*% A); O <- Matrix::colSums(A * sfc)
  ic <- match(paste("c", pp$shared, sep = "|"), levels(cell)); ik <- match(paste("k", pp$shared, sep = "|"), levels(cell))
  KcS <- rowSums(K[, ic, drop = FALSE]); KkS <- rowSums(K[, ik, drop = FALSE]); fin <- KcS > 0 & KkS > 0
  dfs <- nC - length(pp$shared) - 1
  if (!any(fin) || dfs <= 0) return(out())
  # the fit's Newton solve, repeated over C' only
  Oc <- O[ic]; Ok <- O[ik]; Tm <- K[fin, ic, drop = FALSE] + K[fin, ik, drop = FALSE]
  OkM <- matrix(Ok, nrow(Tm), length(Ok), byrow = TRUE)
  th <- log(KcS[fin] / sum(Oc)) - log(KkS[fin] / sum(Ok))
  for (it in 1:200) {
    Ec <- outer(exp(th), Oc); D <- Ec + OkM; muc <- Tm * Ec / D
    f <- rowSums(muc) - KcS[fin]; Ii <- rowSums(muc * OkM / D)
    st <- pmax(pmin(f / Ii, 1), -1); st[!is.finite(st)] <- 0; th <- th - st
    if (max(abs(st)) < 1e-10) break
  }
  Ec <- outer(exp(th), Oc); D <- Ec + OkM; a <- Tm / D                  # control rate per unit Size_Factor
  Rc <- a * exp(th); Rk <- a                                            # rows = genes: exp(th) recycles down columns
  w <- (a * Ec) / pmax(Tm, 1e-300)                                      # w_b = mu_cb / T_b
  I <- rowSums((a * Ec) * (a * OkM) / pmax(Tm, 1e-300))
  ci <- as.integer(cell); isC <- grepl("^c\\|", levels(cell))[ci]
  bj <- match(sub("^[ck]\\|", "", levels(cell))[ci], pp$shared)
  CM <- matrix(isC, sum(fin), nC, byrow = TRUE)
  MU <- sweep(ifelse(CM, Rc[, bj, drop = FALSE], Rk[, bj, drop = FALSE]), 2, sfc, "*")
  Ym <- as.matrix(Yc[fin, , drop = FALSE])
  Wm <- w[, bj, drop = FALSE]; Cm <- ifelse(CM, 1 - Wm, -Wm)
  H <- MU / Tm[, bj, drop = FALSE] + Cm^2 * MU / I
  use <- H < 0.99
  U <- rowSums(ifelse(use, Cm^2 * (Ym - MU)^2 / (1 - pmin(H, 0.99))^2, 0))
  nd <- rowSums(!use); dropped[fin] <- nd
  rf <- (U / I^2) / (disp_fit[fin] / I); rf[nd > 0] <- NA_real_; rho[fin] <- rf
  ok <- fin & is.finite(rho) & rho > 0
  if (sum(ok) >= 50) {
    fd <- limma::fitFDist(rho[ok], df1 = dfs); d0 <- fd$df2; s0 <- fd$scale
    post[ok] <- if (is.finite(d0)) (dfs * rho[ok] + d0 * s0) / (dfs + d0) else s0
    post[fin & !ok] <- max(1, s0)
  }
  stopifnot(all(is.finite(post) & post > 0))
  out()
}
