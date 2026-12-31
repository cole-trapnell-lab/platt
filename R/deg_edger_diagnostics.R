# Diagnostics that are drawn from a saved fit alone, without any new inference.


#' Which curve height do the genes of each expression level support?
#'
#' Quantity: for a group of genes with similar UMI totals, the median dispersion h that explains
#' their counts best, with a nominal 95% interval. It checks the learned curve: the curve's shape
#' and penalties are not used, only its spread.
#'
#' Formula: log evidence(h) = sum over the genes of log sum_u P(u | h, tau) prod_h' A_gh'(u), with the
#' terms of edger_log_marginal_likelihood(). The interval holds every h within 1.92 of the maximum.
#'
#' Genes are treated as independent, so the intervals are too narrow if genes vary together.
#'
#' @param fit An edger_fit made with keep_likelihoods = TRUE.
#' @param dispersion "cell" or "embryo".
#' @param group_limits Limits of the groups in total UMIs (all embryos).
#' @param heights Values of h to try.
#' @return Data frame, one row per group that has genes (no rows if all genes have too few UMIs):
#'   `from`, `to`, `typical_umis`, `n_genes`, `best`, `lower_95`, `upper_95`, `curve`.
#' @noRd
edger_curve_evidence <- function(fit, dispersion, group_limits = c(10^seq(1, 4, by = 0.15), Inf), heights = NULL) {
  prior <- fit$priors[[dispersion]]
  if (is.null(prior$likelihoods)) {
    stop("This fit has no likelihoods for \"", dispersion, "\". ",
         "Fit again with edger_settings(keep_likelihoods = TRUE).", call. = FALSE)
  }
  log_grid <- log(edger_dispersion_grid(fit, dispersion))
  if (is.null(heights)) {
    heights <- if (dispersion == "cell") c(1e-2, 1e3) else c(1e-4, 10)
    heights <- exp(seq(log(heights[1]), log(heights[2]), length.out = 141))
  }
  genes <- edger_dispersion_table(fit, dispersion)
  group <- cut(genes$gene_umis_all_embryos, group_limits, right = FALSE, labels = FALSE)

  evidence_by_level <- edger_evidence_by_level(prior, log_grid)
  log_evidence <- matrix(vapply(log(heights), function(height) {
    at_height <- edger_normal_on_grid(height, prior$spread_between_genes, log_grid)$probability
    log(pmax(drop(evidence_by_level %*% t(at_height)), EDGER_SMALLEST_PROBABILITY))
  }, numeric(nrow(genes))), nrow = nrow(genes))

  no_groups <- data.frame(from = numeric(0), to = numeric(0), typical_umis = numeric(0), n_genes = integer(0),
                          best = numeric(0), lower_95 = numeric(0), upper_95 = numeric(0), curve = numeric(0))
  rows <- lapply(sort(unique(group[!is.na(group)])), function(index) {
    members <- which(group == index)
    support <- edger_evidence_interval(log(heights), colSums(log_evidence[members, , drop = FALSE]))
    typical_umis <- exp(mean(log(genes$gene_umis_all_embryos[members])))
    data.frame(
      from = group_limits[index],
      to = min(group_limits[index + 1], max(genes$gene_umis_all_embryos)),
      typical_umis = typical_umis,
      n_genes = length(members),
      best = exp(support[["best"]]),
      lower_95 = exp(support[["lower"]]),
      upper_95 = exp(support[["upper"]]),
      curve = edger_curve_at_umis(prior, typical_umis, fit$settings$constants)
    )
  })
  do.call(rbind, c(list(no_groups), rows))
}


#' Evidence of every gene for its general level u: prod_h A_gh(u), see edger_evidence_by_set()
#' @noRd
edger_evidence_by_level <- function(prior, log_grid) {
  if (length(prior$likelihoods) == 1) {
    return(prior$likelihoods[[1]])
  }
  kernels <- edger_set_kernels(prior$spread_between_collections, c(0, prior$collection_shifts), log_grid)
  Reduce(`*`, edger_evidence_by_set(prior$likelihoods, kernels))
}


#' Maximum of a log evidence curve and the interval within 1.92 of it, by spline interpolation
#'
#' Each end is searched between the outermost tried height inside the interval and its neighbour
#' outside. An interval that reaches the end of the tried heights stops there.
#' @noRd
edger_evidence_interval <- function(log_heights, log_evidence) {
  drop_for_95 <- stats::qchisq(0.95, df = 1) / 2
  n <- length(log_heights)
  curve <- stats::splinefun(log_heights, log_evidence, method = "natural")
  top <- which.max(log_evidence)
  peak <- stats::optimize(curve, log_heights[c(max(1, top - 1), min(n, top + 1))], maximum = TRUE)
  excess <- function(height) curve(height) - peak$objective + drop_for_95

  inside <- range(peak$maximum, log_heights[log_evidence - peak$objective > -drop_for_95])
  below <- log_heights[log_heights < inside[1]]
  above <- log_heights[log_heights > inside[2]]
  c(
    best = peak$maximum,
    lower = if (length(below) == 0) log_heights[1] else stats::uniroot(excess, c(max(below), inside[1]))$root,
    upper = if (length(above) == 0) log_heights[n] else stats::uniroot(excess, c(inside[2], min(above)))$root
  )
}


#' The learned curve (a median) at given UMI totals over all embryos
#' @noRd
edger_curve_at_umis <- function(prior, gene_umis_all_embryos, constants) {
  z <- edger_expression_score(gene_umis_all_embryos, prior$expression_center, prior$expression_scale, constants)
  exp(edger_curve_height(z, prior$curve))
}


#' @noRd
edger_dispersion_grid <- function(fit, dispersion) {
  constants <- fit$settings$constants
  if (dispersion == "cell") constants$cell_dispersion_grid else constants$embryo_dispersion_grid
}


#' Gene estimates of one dispersion, with the genes' UMI totals over all embryos
#' @noRd
edger_dispersion_table <- function(fit, dispersion) {
  estimates <- if (dispersion == "cell") fit$cell_variance else fit$embryo_variance
  if (is.null(estimates) || is.null(fit$priors[[dispersion]])) {
    stop("This fit has no learned ", dispersion, " dispersion.", call. = FALSE)
  }
  estimates$gene_umis_all_embryos <- fit$results$gene_umis_all_embryos[match(estimates$gene_id, fit$results$gene_id)]
  estimates
}


#' Draw how the dispersions were learned: the typical gene, the spread, the single genes
#'
#' One row for C (if present) and one for B. Left: the learned median and what groups of genes
#' support by themselves (needs keep_likelihoods = TRUE; left empty otherwise). Middle: the band that
#' holds the middle 90% of genes, from the learned spreads. Right: gene estimates, and the 90%
#' posterior intervals of a few genes.
#'
#' Stops if no fitted gene has `min_umis` UMIs.
#'
#' @param fit An edger_fit with learned dispersions (not original edgeR).
#' @param min_umis Genes with fewer UMIs over all embryos are not drawn.
#' @return Invisibly, the numbers that were drawn: a list with `cell` and `embryo`, each with
#'   `evidence` (one row per group of genes; NULL without likelihoods), `genes` (the drawn genes) and
#'   `band` (the factor from the curve to the edge of the band).
#' @export
plot_edger_dispersions <- function(fit, min_umis = 10) {
  shown <- c("cell", "embryo")[c(!is.null(fit$priors$cell), !is.null(fit$priors$embryo))]
  if (length(shown) == 0) {
    stop("This fit has no learned dispersions.", call. = FALSE)
  }
  if (!any(edger_dispersion_table(fit, shown[1])$gene_umis_all_embryos >= min_umis)) {
    stop("No fitted gene has at least ", min_umis, " UMIs. Try a smaller min_umis.", call. = FALSE)
  }
  old_settings <- graphics::par(mfrow = c(length(shown), 3), mar = c(4, 5, 2.5, 0.5), las = 1)
  on.exit(graphics::par(old_settings))
  drawn <- lapply(shown, function(name) edger_draw_dispersion(fit, name, min_umis))
  invisible(stats::setNames(drawn, shown))
}


#' @noRd
edger_draw_dispersion <- function(fit, dispersion, min_umis) {
  color <- if (dispersion == "cell") "#0072B2" else "#D55E00"
  axis_label <- if (dispersion == "cell") "C, between cells" else "B, between embryos"
  prior <- fit$priors[[dispersion]]
  genes <- edger_dispersion_table(fit, dispersion)
  genes <- genes[genes$gene_umis_all_embryos >= min_umis, ]
  genes <- genes[order(genes$gene_umis_all_embryos), ]
  umis <- genes$gene_umis_all_embryos
  spread <- sqrt(sum(c(prior$spread_between_genes, prior$spread_between_collections)^2, na.rm = TRUE))
  band <- exp(stats::qnorm(0.95) * spread)
  limits <- range(genes$curve / band, genes$curve * band, genes$estimate)

  open_panel <- function(title) {
    graphics::plot(range(umis), limits, log = "xy", type = "n",
                   xlab = "UMIs of the gene, all embryos", ylab = "", main = title, cex.main = 1)
    graphics::title(ylab = axis_label, line = 4)
  }
  draw_curve <- function() graphics::lines(umis, genes$curve, lwd = 2)

  evidence <- NULL
  open_panel("The typical gene")
  if (!is.null(prior$likelihoods)) {
    evidence <- edger_curve_evidence(fit, dispersion)
    if (nrow(evidence) > 0) {
      graphics::rect(evidence$from, evidence$lower_95, evidence$to, evidence$upper_95, col = color, border = "white")
    }
  }
  draw_curve()

  open_panel("Spread across genes")
  graphics::polygon(c(umis, rev(umis)), c(genes$curve / band, rev(genes$curve * band)),
                    col = grDevices::adjustcolor(color, 0.3), border = NA)
  draw_curve()

  open_panel("Single genes")
  graphics::points(umis, genes$estimate, pch = 16, cex = 0.3, col = grDevices::adjustcolor(color, 0.3))
  examples <- unique(round(seq(1, nrow(genes), length.out = 14)))
  graphics::segments(umis[examples], genes$lower_90[examples], y1 = genes$upper_90[examples],
                     col = color, lwd = 2)
  graphics::points(umis[examples], genes$estimate[examples], pch = 21, bg = color, col = "white")
  draw_curve()
  list(evidence = evidence, genes = genes, band = band)
}
