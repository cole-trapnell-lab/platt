# Knockout-vs-control fit with a collection batch term (closed_form_batch_coefficients), the centring on
# genes counted in both groups (contrast_helper), the no_shared_batch_umis gate, and the collection-matched
# null draws (build_empirical_null).

make_batch_pb_cds <- function(ng = 120, seed = 3) {
  set.seed(seed)
  # batches b1-b3 hold both groups; b4 holds controls only
  batch <- c(rep(c("b1", "b2", "b3"), each = 6), rep("b4", 5), rep(c("b1", "b2", "b3"), each = 3))
  pert <- c(rep("Control", 23), rep("KO", 9))
  ns <- length(pert)
  sf <- runif(ns, 10, 80)
  base <- exp(runif(ng, -5, 0))
  beff <- c(b1 = 0, b2 = 0.7, b3 = -0.5, b4 = 1.2)
  mu <- outer(base, sf) * exp(matrix(beff[batch], ng, ns, byrow = TRUE))
  mu[1:10, pert == "KO"] <- mu[1:10, pert == "KO"] * 3
  Y <- matrix(rpois(ng * ns, mu), ng, ns, dimnames = list(paste0("g", 1:ng), paste0("pb", 1:ns)))
  Y[11:14, batch %in% c("b1", "b2", "b3")] <- 0                       # counts only in the controls-only batch
  cds <- suppressWarnings(monocle3::new_cell_data_set(methods::as(Y, "CsparseMatrix"),
    cell_metadata = data.frame(cell_group = "ct1", perturbation = pert, collection_batch = batch,
                               num_cells_in_group = sf, row.names = colnames(Y)),
    gene_metadata = data.frame(id = rownames(Y), gene_short_name = rownames(Y), row.names = rownames(Y))))
  SummarizedExperiment::colData(cds)$Size_Factor <- sf
  cds
}

test_that("batch-term fit matches glm's estimate and the quasi-Poisson standard error", {
  skip_if_not_installed("monocle3")
  cds <- make_batch_pb_cds()
  cf <- platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = "collection_batch", embryo_se = FALSE)
  Y <- as.matrix(SingleCellExperiment::counts(cds)); cd <- as.data.frame(SummarizedExperiment::colData(cds))
  cd$perturbation <- factor(cd$perturbation, levels = c("Control", "KO"))
  for (g in c("g1", "g5", "g30", "g77")) {
    d <- data.frame(y = Y[g, ], pert = cd$perturbation, b = factor(cd$collection_batch), sf = cd$Size_Factor)
    fit <- stats::glm(y ~ 0 + pert + b, family = stats::quasipoisson(), offset = log(sf), data = d,
                      control = stats::glm.control(epsilon = 1e-14, maxit = 100))
    theta <- unname(stats::coef(fit)["pertKO"] - stats::coef(fit)["pertControl"])
    est <- cf$coefficients[g, "KO"] - cf$coefficients[g, "Control"]
    expect_equal(unname(est), theta, tolerance = 1e-6)
    # the Pearson dispersion matches glm's; with it, the quadrature sum of the two levels' standard errors
    # is glm's standard error of the contrast
    phi <- summary(fit)$dispersion
    expect_equal(unname(cf$sigma[g == rownames(Y)]), phi, tolerance = 1e-6)
    v_glm <- as.numeric(c(-1, 1, 0, 0, 0) %*% (summary(fit)$cov.unscaled * phi) %*% c(-1, 1, 0, 0, 0))
    se2 <- (cf$stdev.unscaled[g, "KO"]^2 + cf$stdev.unscaled[g, "Control"]^2) / cf$disp_fit[g == rownames(Y)] * phi
    expect_equal(unname(se2), v_glm, tolerance = 1e-5)
  }
})

test_that("one shared batch gives the pooled fit's contrast; genes with no shared counts take the pooled fit", {
  skip_if_not_installed("monocle3")
  cds <- make_batch_pb_cds()
  one <- cds[, SummarizedExperiment::colData(cds)$collection_batch == "b1"]
  cb <- platt:::closed_form_batch_coefficients(one, term = "perturbation", batch_col = "collection_batch", embryo_se = FALSE)
  po <- platt:::closed_form_state_coefficients(one, term = "perturbation")
  both <- Matrix::rowSums(SingleCellExperiment::counts(one)[, SummarizedExperiment::colData(one)$perturbation == "KO"]) > 0 &
    Matrix::rowSums(SingleCellExperiment::counts(one)[, SummarizedExperiment::colData(one)$perturbation == "Control"]) > 0
  expect_equal((cb$coefficients[, "KO"] - cb$coefficients[, "Control"])[both],
               (po$coefficients[, "KO"] - po$coefficients[, "Control"])[both], tolerance = 1e-8)
  expect_equal(sqrt(cb$stdev.unscaled[, "KO"]^2 + cb$stdev.unscaled[, "Control"]^2)[both],
               sqrt(po$stdev.unscaled[, "KO"]^2 + po$stdev.unscaled[, "Control"]^2)[both], tolerance = 1e-8)
  # g11-g14 have counts only in b4 (controls only): no information about the contrast, pooled coefficients
  cf <- platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = "collection_batch")
  pooled <- platt:::closed_form_state_coefficients(cds, term = "perturbation")
  expect_equal(cf$coefficients[paste0("g", 11:14), ], pooled$coefficients[paste0("g", 11:14), ])
  # dispatch through closed_form_state_coefficients
  expect_identical(platt:::closed_form_state_coefficients(cds, term = "perturbation", batch_col = "collection_batch"), cf)
})

test_that("batch-term fit stops on more than one perturbation or a missing batch", {
  skip_if_not_installed("monocle3")
  cds <- make_batch_pb_cds()
  bad <- cds; SummarizedExperiment::colData(bad)$perturbation[1:3] <- "KO2"
  expect_error(platt:::closed_form_batch_coefficients(bad, term = "perturbation", batch_col = "collection_batch"),
               "one perturbation")
  bad <- cds; SummarizedExperiment::colData(bad)$collection_batch[2] <- NA
  expect_error(platt:::closed_form_batch_coefficients(bad, term = "perturbation", batch_col = "collection_batch"),
               "no 'collection_batch'")
  expect_error(platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = "nope"), "not in")
})

test_that("contrast_helper centres on the genes with UMIs in both groups", {
  ids <- paste0("g", 1:300)
  # 100 genes at equal levels, 200 absent from state A (its floor value)
  a <- c(rep(-3, 100), rep(-8, 200)); b <- rep(-3, 300)
  PEM <- cbind(A = a, B = b); rownames(PEM) <- ids
  PSEM <- cbind(A = c(rep(0.2, 100), rep(3, 200)), B = rep(0.2, 300)); rownames(PSEM) <- ids
  counts <- cbind(A = c(rep(50, 100), rep(0, 200)), B = rep(50, 300)); rownames(counts) <- ids
  run <- function(cnt) suppressMessages(contrast_helper("A", "B", PEM, PSEM, n = 10, prefix = "x",
                                                        ash.control = list(mode = c(-10, 10)), counts = cnt))
  old <- run(NULL); new <- run(counts)
  # the previous centre is the median of all 300 (the floor genes'), which moves the 100 equal genes to +5
  expect_equal(unname(old$x_raw_lfc[1:100]), rep(5, 100))
  expect_equal(unname(new$x_raw_lfc[1:100]), rep(0, 100))
  # no gene counted in both: previous rule
  none <- counts; none[, "A"] <- 0
  expect_equal(run(none)$x_raw_lfc, old$x_raw_lfc)
})

test_that("no_shared_batch_umis gates only a batch-term table", {
  deg <- tibble::tibble(gene_short_name = c("a", "b", "c", "d"), id = c("a", "b", "c", "d"), cell_group = "ct",
                        log_mean_expression = 0, perturb_to_ctrl_shrunken_lfc = c(2, 2, 2, 2),
                        perturb_to_ctrl_shrunken_lfc_se = 0.2, perturb_to_ctrl_p_value = 1e-6)
  # no tail table here, so the previous rule (ashr alone where the tail is missing) is the one that can call
  model <- list(surf = NULL, taus = NULL)
  ann <- function(d) suppressMessages(annotate_empirical_fdr_model(model, d, gates = .EFDR_DEFAULT_GATES, fdr_rule = "both"))
  plain <- ann(deg)
  expect_true(all(is.na(plain$gate_reason)))
  bt <- dplyr::mutate(deg, n_shared_batches = c(2L, 2L, 0L, NA), umi_pert_shared = c(5, 0, 0, 0), umi_ctrl_shared = c(9, 0, 0, 0))
  out <- ann(bt)
  # d: no batch-term fit behind the row (NA), so not gated
  expect_equal(out$gate_reason, c(NA, "no_shared_batch_umis", "no_shared_batch_umis", NA))
  expect_equal(out$empirical_p[2:3], c(1, 1))
  expect_equal(out$empirical_fdr[2:3], c(1, 1))
  expect_lt(out$empirical_fdr[1], 0.05)
  expect_equal(attr(out, "efdr_stats")$n_gate_no_shared_batch, 2L)
  # a table carrying the columns empty (a fit without the batch term) is not gated at all
  allna <- dplyr::mutate(deg, n_shared_batches = NA_integer_, umi_pert_shared = NA_real_, umi_ctrl_shared = NA_real_)
  expect_true(all(is.na(ann(allna)$gate_reason)))
  # off when not listed
  off <- suppressMessages(annotate_empirical_fdr_model(model, bt, gates = c("too_few_embryos")))
  expect_true(all(is.na(off$gate_reason)))
})

test_that("collection-matched draws copy a knockout's collections and take half of each, by timepoint", {
  cd <- S4Vectors::DataFrame(
    embryo_ID = sprintf("e%02d", 1:30),
    collection_batch = rep(c("1", "2", "3"), each = 10),
    timepoint = rep(c(rep("18", 6), rep("24", 3), "48"), 3))
  sets <- list(c("1"), c("1", "2"), c("2", "3"), c("9"))   # the last shares no collection with the controls
  dr <- platt:::.efdr_collection_matched_draws(cd, "embryo_ID", "collection_batch", "timepoint", sets, n_draws = 40, seed = 42)
  expect_equal(nrow(dr), 40)
  e2b <- setNames(cd$collection_batch, cd$embryo_ID); e2t <- setNames(cd$timepoint, cd$embryo_ID)
  for (i in seq_len(nrow(dr))) {
    expect_identical(dr$collections[[i]], sort(sets[[dr$knockout[i]]]))
    picked <- dr$embryos[[i]]
    expect_true(all(e2b[picked] %in% dr$collections[[i]]))
    for (b in intersect(dr$collections[[i]], c("1", "2", "3"))) {
      tab <- table(factor(e2t[picked][e2b[picked] == b], levels = c("18", "24", "48")))
      expect_equal(as.integer(tab[c("18", "24")]), c(3L, 1L))     # half of 6, half of 3 (rounded down)
      expect_true(tab[["48"]] %in% 0:1)                             # a lone embryo: in or out
    }
  }
  expect_false(4L %in% dr$knockout)                                # its draws are empty, so redrawn
  # reproducible
  expect_identical(dr, platt:::.efdr_collection_matched_draws(cd, "embryo_ID", "collection_batch", "timepoint", sets, n_draws = 40, seed = 42))
  expect_error(platt:::.efdr_collection_matched_draws(cd, "embryo_ID", "collection_batch", "timepoint", list(), 5), "collection_sets")
})

test_that("embryo-based standard error is glm's leverage-corrected sandwich, moderated across genes", {
  skip_if_not_installed("monocle3")
  cds <- make_batch_pb_cds(ng = 200)
  qp <- platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = "collection_batch", embryo_se = FALSE)
  em <- platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = "collection_batch")
  pp <- platt:::.contrast_batch_parts(cds, "perturbation", "collection_batch")
  es <- platt:::.embryo_se_ratio(SingleCellExperiment::counts(cds), SummarizedExperiment::colData(cds)$Size_Factor, pp, qp$disp_fit)
  # the default scales both levels' standard errors by sqrt(rho_post); the effect is unchanged
  expect_equal(em$stdev.unscaled, qp$stdev.unscaled * sqrt(es$rho_post))
  expect_equal(em$coefficients, qp$coefficients)
  # the unmoderated variance rho * phi / I is the HC3 sandwich of the Poisson glm over the shared collections
  Y <- as.matrix(SingleCellExperiment::counts(cds)); cd <- as.data.frame(SummarizedExperiment::colData(cds))
  inC <- cd$collection_batch %in% pp$shared
  for (g in c("g1", "g5", "g30", "g77")) {
    expect_true(is.finite(es$rho[match(g, rownames(Y))]))
    d <- data.frame(y = Y[g, inC], ko = as.numeric(cd$perturbation[inC] == "KO"), b = factor(cd$collection_batch[inC]),
                    sf = cd$Size_Factor[inC])
    fit <- stats::glm(y ~ 0 + b + ko, family = stats::poisson(), offset = log(sf), data = d,
                      control = stats::glm.control(epsilon = 1e-14, maxit = 100))
    X <- stats::model.matrix(fit); h <- stats::hatvalues(fit); r <- d$y - stats::fitted(fit)
    B <- solve(crossprod(X * sqrt(stats::fitted(fit))))
    V <- B %*% crossprod(X * (r / (1 - h))) %*% B
    i <- match(g, rownames(Y))
    I <- 1 / B["ko", "ko"]
    expect_equal(unname(es$rho[i] * qp$disp_fit[i] / I), V["ko", "ko"], tolerance = 1e-6)
  }
  # moderation: rho_post lies between rho and the prior scale
  ok <- is.finite(es$rho)
  expect_true(all(es$rho_post[ok] >= pmin(es$rho[ok], es$prior_scale) - 1e-12 &
                  es$rho_post[ok] <= pmax(es$rho[ok], es$prior_scale) + 1e-12))
  # genes with no counts in the shared collections on one side keep the fit's standard error
  noinfo <- !(rowSums(Y[, inC & cd$perturbation == "KO"]) > 0 & rowSums(Y[, inC & cd$perturbation == "Control"]) > 0)
  expect_true(all(es$rho_post[noinfo] == 1))
})

test_that("embryo-based standard error: a gene whose effect rests on one embryo falls back, never collapses", {
  skip_if_not_installed("monocle3")
  cds <- make_batch_pb_cds(ng = 200)
  cd <- SummarizedExperiment::colData(cds)
  # keep one knockout embryo in b1; genes g15-g24 have counts only in b1, where that embryo alone sets their
  # effect (leverage 1, residual 0): the plain sandwich would be 0 for them
  drop <- which(cd$perturbation == "KO" & cd$collection_batch == "b1")[-1]
  cds <- cds[, -drop]; cd <- SummarizedExperiment::colData(cds)
  Y <- as.matrix(SingleCellExperiment::counts(cds)); Y[15:24, cd$collection_batch %in% c("b2", "b3")] <- 0
  Y[15:24, cd$collection_batch == "b1"] <- Y[15:24, cd$collection_batch == "b1"] + 3L
  SingleCellExperiment::counts(cds) <- methods::as(Y, "CsparseMatrix")
  qp <- platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = "collection_batch", embryo_se = FALSE)
  pp <- platt:::.contrast_batch_parts(cds, "perturbation", "collection_batch")
  es <- platt:::.embryo_se_ratio(SingleCellExperiment::counts(cds), cd$Size_Factor, pp, qp$disp_fit)
  expect_true(is.finite(es$prior_scale))
  expect_true(all(is.na(es$rho[15:24])))
  expect_equal(es$rho_post[15:24], rep(max(1, es$prior_scale), 10))
})

test_that("the empirical null's statistic travels with the model and must match the annotation", {
  null <- tibble::tibble(gene_short_name = paste0("g", 1:400), cell_group = "ct", log_mean_expression = -2,
                         z = stats::rnorm(400), n_pert_cells = 50, n_ctrl_cells = 500, tested = TRUE)
  m_old <- suppressMessages(train_efdr_model(null, by_embryos = FALSE))
  expect_identical(m_old$statistic, "shrunken")                    # a null without the attribute predates the choice
  attr(null, "statistic") <- "unshrunken"
  m <- suppressMessages(train_efdr_model(null, by_embryos = FALSE))
  expect_identical(m$statistic, "unshrunken")
  deg <- tibble::tibble(gene_short_name = c("a", "b"), id = c("a", "b"), cell_group = "ct", log_mean_expression = -2,
                        perturb_to_ctrl_raw_lfc = c(3, 0.1), perturb_to_ctrl_raw_lfc_se = c(0.5, 0.5),
                        perturb_to_ctrl_shrunken_lfc = c(0, 0), perturb_to_ctrl_shrunken_lfc_se = c(0.5, 0.5),
                        perturb_to_ctrl_p_value = 0.5, n_pert_cells = 50, n_ctrl_cells = 500)
  out <- suppressMessages(annotate_empirical_fdr_model(m, deg, gates = character()))
  expect_equal(out$z, c(6, 0.2))                                    # raw_lfc / raw_lfc_se
  expect_identical(attr(out, "efdr_stats")$statistic, "unshrunken")
  expect_error(suppressMessages(annotate_empirical_fdr_model(m, deg, gates = character(), statistic = "shrunken")),
               "built on 'unshrunken'")
  old <- suppressMessages(annotate_empirical_fdr_model(m_old, deg, gates = character()))
  expect_equal(old$z, c(0, 0))                                      # shrunken_lfc / shrunken_lfc_se
  # a table decorated before carries a z, possibly another statistic's: re-pricing it uses the model's statistic
  expect_equal(suppressMessages(annotate_empirical_fdr_model(m, dplyr::mutate(deg, z = c(0, 0)), gates = character()))$z,
               c(6, 0.2))
  # a standard error that is not positive leaves the statistic undefined
  bad <- dplyr::mutate(deg, perturb_to_ctrl_raw_lfc_se = c(0, 0.5))
  expect_equal(suppressMessages(annotate_empirical_fdr_model(m, bad, gates = character()))$statistic_undefined, c(TRUE, FALSE))
  expect_error(suppressMessages(annotate_empirical_fdr_model(m, dplyr::select(deg, -perturb_to_ctrl_raw_lfc_se), gates = character())),
               "lacks perturb_to_ctrl_raw_lfc_se")
})
